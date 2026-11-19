"""Cross-sample descriptive tables from the upstream modules that are enabled.

One row per configured sample (long tables: one row per sample and category). A missing number is
``NA``; a genuine zero stays ``0``. Upstream rows carry the public state of the sample's own
``status.json``. A table whose upstream module is not enabled is not written and the table-level
``status.json`` records ``disabled`` (or ``unavailable`` when the samples bring no contigs). An
enabled module with a missing or inconsistent input is an error, never a silent skip.
"""

from __future__ import annotations

import argparse
import json
import statistics
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from lib.fasta import n50, sequence_lengths  # noqa: E402
from lib.states import (  # noqa: E402
    COMPLETED,
    DISABLED,
    EMPTY_CANDIDATES,
    UNAVAILABLE,
    public_state,
    write_status,
)
from lib.tables import read_tsv, write_tsv  # noqa: E402

TABLES = ("qc", "assembly", "candidate_support", "viral_quality", "catalog")
SKIP_STATES = (DISABLED, UNAVAILABLE)
QC_FIELDS = [
    "sample",
    "reads_before",
    "reads_after",
    "retention_percent",
    "q20_percent",
    "q30_percent",
    "gc_percent",
    "state",
]
ASSEMBLY_FIELDS = ["sample", "origin", "contigs", "total_bases", "n50", "max_length", "state"]
SUPPORT_FIELDS = ["sample", "support", "candidates", "state"]
QUALITY_FIELDS = ["sample", "checkv_quality", "count", "state"]
CATALOG_FIELDS = [
    "votus",
    "total_bases",
    "min_length",
    "median_length",
    "max_length",
    "clustered_members",
    "singleton_votus",
    "state",
]
# CheckV's own categories plus the label for a blank category; unseen labels are appended, not dropped.
CHECKV_CATEGORIES = (
    "Complete",
    "High-quality",
    "Medium-quality",
    "Low-quality",
    "Not-determined",
    "Unresolved",
)


def load_status(path: Path) -> dict:
    """Parsed upstream ``status.json``; a missing file raises."""
    record = json.loads(path.read_text(encoding="utf-8"))
    if not isinstance(record, dict) or "state" not in record:
        raise ValueError(f"{path}: status record without a state")
    return record


def sample_file(results: Path, module: str, sample: str, name: str) -> Path:
    return results / module / sample / name


def fastp_value(record: dict, path: Path, section: str, key: str) -> float:
    try:
        return record["summary"][section][key]
    except KeyError as exc:
        raise ValueError(f"{path}: fastp summary.{section}.{key} is missing") from exc


def qc_row(sample: str, results: Path) -> dict:
    """fastp counts; rates come from ``after_filtering``. Undefined ratios are NA, not 0."""
    path = sample_file(results, "qc", sample, "fastp.json")
    record = json.loads(path.read_text(encoding="utf-8"))
    before = int(fastp_value(record, path, "before_filtering", "total_reads"))
    after = int(fastp_value(record, path, "after_filtering", "total_reads"))
    row = {"sample": sample, "reads_before": before, "reads_after": after}
    row["retention_percent"] = 100 * after / before if before else None
    for name, key in (("q20_percent", "q20_rate"), ("q30_percent", "q30_rate"), ("gc_percent", "gc_content")):
        row[name] = 100 * float(fastp_value(record, path, "after_filtering", key)) if after else None
    row["state"] = public_state(load_status(sample_file(results, "qc", sample, "status.json"))["state"])
    return row


def qc_table(samples: list[str], results: Path) -> list[dict]:
    return [qc_row(sample, results) for sample in samples]


def assembly_row(sample: str, fasta: Path, origin: str, results: Path) -> dict:
    """Contig statistics computed from the FASTA that downstream modules actually use."""
    lengths = list(sequence_lengths(fasta).values())
    state = COMPLETED
    if origin == "produced":
        state = public_state(load_status(sample_file(results, "assembly", sample, "status.json"))["state"])
    if not lengths:
        state = EMPTY_CANDIDATES
    return {
        "sample": sample,
        "origin": origin,
        "contigs": len(lengths),
        "total_bases": sum(lengths),
        "n50": n50(lengths),
        "max_length": max(lengths, default=None),
        "state": state,
    }


def assembly_table(samples: list[str], contigs: dict[str, str], origin: str, results: Path) -> list[dict]:
    return [assembly_row(sample, Path(contigs[sample]), origin, results) for sample in samples]


def support_counts(path: Path) -> tuple[dict[str, int], list[str]]:
    """Counts for ``any``, ``multi_tool`` and each tool seen in ``source_tools``; plus the tools seen."""
    _, rows = read_tsv(path, required=["candidate_id", "source_tools"])
    counts = {"any": len(rows), "multi_tool": 0}
    for row in rows:
        tools = sorted({tool.strip() for tool in row["source_tools"].split(",") if tool.strip()})
        counts["multi_tool"] += len(tools) > 1
        for tool in tools:
            counts[tool] = counts.get(tool, 0) + 1
    return counts, sorted(key for key in counts if key not in ("any", "multi_tool"))


def candidate_support_table(samples: list[str], results: Path) -> list[dict]:
    """Long table; a tool selected for the run but supporting no candidate is a real 0."""
    gathered = {}
    for sample in samples:
        status = load_status(sample_file(results, "viral_detection", sample, "status.json"))
        counts, seen = support_counts(sample_file(results, "viral_detection", sample, "sources.tsv"))
        gathered[sample] = (public_state(status["state"]), counts, set(seen) | set(status["tools"]))
    tools = sorted(set().union(*(item[2] for item in gathered.values()))) if gathered else []
    rows = []
    for sample, (state, counts, _) in gathered.items():
        for support in ["any", "multi_tool", *tools]:
            rows.append(
                {"sample": sample, "support": support, "candidates": counts.get(support, 0), "state": state}
            )
    return rows


def quality_rows(sample: str, results: Path) -> list[dict]:
    """CheckV category counts of the final candidates, one per row of ``decisions.tsv`` (a whole
    candidate, or a CheckV viral region of one, with the class its decision read); not one per CheckV
    parent. Every fixed category gets a row, absent ones are a real 0."""
    state = public_state(load_status(sample_file(results, "viral_quality", sample, "status.json"))["state"])
    _, records = read_tsv(
        sample_file(results, "viral_quality", sample, "decisions.tsv"),
        required=["contig_id", "checkv_quality"],
    )
    counts = {name: 0 for name in CHECKV_CATEGORIES}
    # decisions.tsv writes CheckV's class in lower case; count it under CheckV's own spelling.
    spelling = {name.lower(): name for name in CHECKV_CATEGORIES}
    for record in records:
        value = record["checkv_quality"]
        label = spelling.get(value.lower(), value) if value else "Unresolved"
        counts[label] = counts.get(label, 0) + 1
    extra = sorted(label for label in counts if label not in CHECKV_CATEGORIES)
    return [
        {"sample": sample, "checkv_quality": label, "count": counts[label], "state": state}
        for label in [*CHECKV_CATEGORIES, *extra]
    ]


def viral_quality_table(samples: list[str], results: Path) -> list[dict]:
    return [row for sample in samples for row in quality_rows(sample, results)]


def whole_number(value: float) -> float | int:
    return int(value) if value == int(value) else value


def cluster_sizes(path: Path) -> list[int]:
    """Member count per cluster from ``representative<TAB>member,member,...`` lines; no header."""
    sizes = []
    for number, line in enumerate(path.read_text(encoding="utf-8").splitlines(), start=1):
        if not line.strip():
            continue
        fields = line.split("\t")
        if len(fields) != 2:
            raise ValueError(f"{path}:{number}: expected representative and members, found {len(fields)}")
        sizes.append(len([member for member in fields[1].split(",") if member]))
    return sizes


def catalog_row(fasta: Path, results: Path) -> dict:
    """Representative statistics; the median is the true median (mean of the middle two when even)."""
    lengths = list(sequence_lengths(fasta).values())
    sizes = cluster_sizes(results / "viral_catalog" / "clusters.tsv")
    if len(sizes) != len(lengths):
        raise ValueError(f"{fasta}: {len(lengths)} representatives but {len(sizes)} clusters in clusters.tsv")
    state = public_state(load_status(results / "viral_catalog" / "status.json")["state"])
    return {
        "votus": len(lengths),
        "total_bases": sum(lengths),
        "min_length": min(lengths, default=None),
        "median_length": whole_number(statistics.median(lengths)) if lengths else None,
        "max_length": max(lengths, default=None),
        "clustered_members": sum(sizes),
        "singleton_votus": sum(size == 1 for size in sizes),
        "state": state,
    }


def build_tables(args: argparse.Namespace) -> dict[str, str]:
    """Write every requested table and return the table-level state of all five."""
    samples = json.loads(args.samples)
    results = Path(args.results)
    out = Path(args.output)
    builders = {
        "qc": (lambda: qc_table(samples, results), QC_FIELDS),
        "assembly": (
            lambda: assembly_table(samples, json.loads(args.contigs), args.assembly_origin, results),
            ASSEMBLY_FIELDS,
        ),
        "candidate_support": (lambda: candidate_support_table(samples, results), SUPPORT_FIELDS),
        "viral_quality": (lambda: viral_quality_table(samples, results), QUALITY_FIELDS),
        "catalog": (lambda: [catalog_row(Path(args.catalog), results)], CATALOG_FIELDS),
    }
    states = json.loads(args.skipped)
    for name in args.tables:
        make, fields = builders[name]
        write_tsv(out / f"{name}.tsv", make(), fields)
        states[name] = COMPLETED
    return states


def check_arguments(args: argparse.Namespace) -> None:
    skipped = json.loads(args.skipped)
    if set(skipped) & set(args.tables) or set(skipped) | set(args.tables) != set(TABLES):
        raise ValueError("--tables and --skipped must partition the five tables")
    if any(state not in SKIP_STATES for state in skipped.values()):
        raise ValueError("--skipped states must be disabled or unavailable")
    if "assembly" in args.tables and not (args.contigs and args.assembly_origin):
        raise ValueError("the assembly table needs --contigs and --assembly-origin")
    if "catalog" in args.tables and not args.catalog:
        raise ValueError("the catalog table needs --catalog")


def parse_arguments(argv: list[str] | None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--samples", required=True, help="JSON list of sample identifiers")
    parser.add_argument("--results", required=True, help="the run's results directory")
    parser.add_argument("--output", required=True, help="output directory results/sample_summary")
    parser.add_argument("--tables", nargs="*", required=True, choices=TABLES)
    parser.add_argument("--skipped", required=True, help="JSON mapping table to disabled or unavailable")
    parser.add_argument("--contigs")
    parser.add_argument("--assembly-origin", choices=["produced", "supplied"])
    parser.add_argument("--catalog")
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> None:
    args = parse_arguments(argv)
    check_arguments(args)
    states = build_tables(args)
    write_status(Path(args.output) / "status.json", COMPLETED, tables={name: states[name] for name in TABLES})


if __name__ == "__main__":
    main()
