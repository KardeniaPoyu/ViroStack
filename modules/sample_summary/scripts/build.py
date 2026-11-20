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

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "workflow/scripts"))

from control.module_hooks import load_hooks  # noqa: E402
from lib.fasta import sequence_lengths  # noqa: E402
from lib.states import (  # noqa: E402
    COMPLETED,
    DISABLED,
    UNAVAILABLE,
    public_state,
    write_status,
)
from lib.tables import read_tsv as read_tsv, write_tsv  # noqa: E402


REPO = Path(__file__).resolve().parents[3]
_assembly_project_sample_features = load_hooks(REPO / "modules/assembly/scripts/project_sample_features.py")
ASSEMBLY_FEATURE_FIELDS = _assembly_project_sample_features.FIELDS
assembly_measurements = _assembly_project_sample_features.assembly_measurements
_qc_project_sample_features = load_hooks(REPO / "modules/qc/scripts/project_sample_features.py")
QC_FEATURE_FIELDS = _qc_project_sample_features.FIELDS
qc_measurements = _qc_project_sample_features.qc_measurements
_viral_detection_project_sample_features = load_hooks(
    REPO / "modules/viral_detection/scripts/project_sample_features.py"
)
candidate_support_rows = _viral_detection_project_sample_features.candidate_support_rows
support_counts = _viral_detection_project_sample_features.support_counts
_viral_quality_project_sample_features = load_hooks(
    REPO / "modules/viral_quality/scripts/project_sample_features.py"
)
CHECKV_CATEGORIES = _viral_quality_project_sample_features.CHECKV_CATEGORIES
recorded_quality_rows = _viral_quality_project_sample_features.recorded_quality_rows

TABLES = ("qc", "assembly", "candidate_support", "viral_quality", "catalog")
SKIP_STATES = (DISABLED, UNAVAILABLE)
QC_FIELDS = ["sample", *QC_FEATURE_FIELDS[1:]]
ASSEMBLY_FIELDS = ["sample", *ASSEMBLY_FEATURE_FIELDS[1:]]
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


def load_status(path: Path) -> dict:
    """Parsed upstream ``status.json``; a missing file raises."""
    record = json.loads(path.read_text(encoding="utf-8"))
    if not isinstance(record, dict) or "state" not in record:
        raise ValueError(f"{path}: status record without a state")
    return record


def sample_file(results: Path, module: str, sample: str, name: str) -> Path:
    return results / module / sample / name


def qc_row(sample: str, results: Path) -> dict:
    """Project the QC producer's measurements into the historical sample column."""
    row = qc_measurements(
        sample,
        sample_file(results, "qc", sample, "fastp.json"),
        sample_file(results, "qc", sample, "status.json"),
    )
    return {"sample": row.pop("sample_id"), **row}


def qc_table(samples: list[str], results: Path) -> list[dict]:
    return [qc_row(sample, results) for sample in samples]


def assembly_row(sample: str, fasta: Path, origin: str, results: Path) -> dict:
    """Project the assembly producer's measurements into the historical sample column."""
    row = assembly_measurements(
        sample, fasta, origin, sample_file(results, "assembly", sample, "status.json")
    )
    return {"sample": row.pop("sample_id"), **row}


def assembly_table(samples: list[str], contigs: dict[str, str], origin: str, results: Path) -> list[dict]:
    return [assembly_row(sample, Path(contigs[sample]), origin, results) for sample in samples]


def candidate_support_table(samples: list[str], results: Path) -> list[dict]:
    return candidate_support_rows(
        samples,
        [sample_file(results, "viral_detection", sample, "sources.tsv") for sample in samples],
        [sample_file(results, "viral_detection", sample, "status.json") for sample in samples],
    )


def quality_rows(sample: str, results: Path) -> list[dict]:
    return recorded_quality_rows(
        sample,
        sample_file(results, "viral_quality", sample, "decisions.tsv"),
        sample_file(results, "viral_quality", sample, "status.json"),
    )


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
