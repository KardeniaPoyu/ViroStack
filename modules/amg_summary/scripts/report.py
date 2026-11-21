"""Produce the established descriptive tables from saved AMG evidence."""

import argparse
import csv
import json
import math
from pathlib import Path
import shutil
import sys
import tempfile

MODULE_SCRIPTS = Path(__file__).resolve().parent
ROOT = MODULE_SCRIPTS.parents[2]
sys.path[:0] = [str(MODULE_SCRIPTS), str(ROOT / "workflow/scripts")]
import amg_tables  # noqa: E402
from amg_context import build_amg_context  # noqa: E402
from lib.contracts import read_product, schema_registry  # noqa: E402
from lib.report_output import stage_report  # noqa: E402
from lib.states import COMPLETED, DISABLED, EMPTY_CANDIDATES, NO_HITS, public_state  # noqa: E402
from summary import source_branches as branch, source_extensions as ext  # noqa: E402

OBSERVED = (COMPLETED, NO_HITS, EMPTY_CANDIDATES)
PER_SAMPLE, AGGREGATE_ONLY, NOT_CHECKED = "per_sample", "aggregate_only", "not_checked"
MODES = ("amg-context", "amg-summary", "amg-host")
GENE_COLUMNS = {
    "amg-context": (
        "scaffold",
        "gene_position",
        "start_position",
        "end_position",
        "amg_flags",
        "evidence_tier",
        "review_reason",
    ),
    "amg-summary": (
        "scaffold",
        "amg_flags",
        "evidence_tier",
        "ko_id",
        "max_tpm",
        "mean_tpm",
        "sample_count",
    ),
    "amg-host": ("scaffold", "evidence_tier", "amg_flags"),
}


def rows(path, required=()):
    with Path(path).open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not reader.fieldnames:
            raise ValueError(f"Missing table header: {path}")
        missing = set(required) - set(reader.fieldnames)
        if missing:
            raise ValueError(f"Missing required columns in {path}: {sorted(missing)}")
        return list(reader)


def source_state(value):
    """A sources.tsv or status.json state word in the public vocabulary (earlier words translated)."""
    return public_state(value or DISABLED)


def check_amg_coordinates(amg, dram):
    """Ensure an ordinal match identifies the same gene in both inputs."""

    def ordinal(row):
        scaffold = (row.get("scaffold") or "").strip()
        number = ext.parse_number(row.get("gene_position"), "gene_position", allow_blank=False)
        if not scaffold or int(number) != number:
            raise ValueError("Invalid gene identity")
        return scaffold, int(number)

    def coordinates(row):
        values = [
            ext.parse_number(row.get(key), key, allow_blank=False)
            for key in ("start_position", "end_position")
        ]
        if any(int(x) != x or x < 1 for x in values) or values[0] > values[1]:
            raise ValueError("Invalid gene coordinates")
        return tuple(int(x) for x in values)

    index = {}
    for row in dram:
        if not (row.get("scaffold") or "").strip() or not (row.get("gene_position") or "").strip():
            continue
        key = ordinal(row)
        if key in index:
            raise ValueError(f"Duplicate DRAM-v gene identity: {key}")
        index[key] = row
    for row in amg:
        key = ordinal(row)
        if key not in index:
            raise ValueError(f"AMG gene absent from DRAM-v annotation: {key}")
        if coordinates(row) != coordinates(index[key]):
            raise ValueError(f"AMG/DRAM-v coordinate mismatch: {key}")


def check_amg_abundance(amg, abundance_rows):
    """The AMG gene table and result_summary's abundance come from one TPM matrix (decision B4-D6).

    amg_evidence writes each carrier's highest and mean TPM, its number of positive samples and, since
    2026-11-20, the positive samples themselves (``max_tpm``, ``mean_tpm``, ``sample_count``,
    ``positive_samples``) from the matrix it read. The KO, carrier and host tables take detection from
    result_summary's abundance, so it must give the same detection; otherwise the gene table and these
    tables would report two matrices (audit V30). The plan stops such a configuration for the run's own
    amg_evidence (CFG020); this check covers an imported gene table too.

    With ``positive_samples`` every carrier's positive samples must be the same samples (``per_sample``).
    A gene table without it (an earlier release, another workflow) can only be compared by its three
    numbers, which two matrices that put a carrier in different samples can share (audit V44): the
    tables then say ``aggregate_only``. Returns how far the check went (``not_checked``: no gene or no
    abundance row).
    """
    if not amg or not abundance_rows:
        return NOT_CHECKED
    missing = {"max_tpm", "mean_tpm", "sample_count"} - set(amg[0])
    if missing:
        raise ValueError(
            f"AMG gene table lacks {sorted(missing)}: cannot confirm it read result_summary's abundance"
        )
    by_sample = "positive_samples" in amg[0]
    tpm, samples = branch.read_abundance_index(abundance_rows)
    policy = amg_tables.amg_abundance_policy(amg)
    checked = set()
    for row in amg:
        scaffold = (row.get("scaffold") or "").strip()
        if scaffold in checked:
            continue
        checked.add(scaffold)
        values = [tpm[sample].get(scaffold, 0.0) for sample in sorted(samples)]
        summary = (max(values, default=0.0), sum(values) / len(values) if values else 0.0)
        positive = sorted(sample for sample in samples if tpm[sample].get(scaffold, 0.0) > 0)
        genes = tuple(
            ext.parse_number(row.get(key), f"AMG {key} {scaffold}", allow_blank=False)
            for key in ("max_tpm", "mean_tpm", "sample_count")
        )
        close = all(math.isclose(a, b, rel_tol=1e-5, abs_tol=1e-9) for a, b in zip(genes, summary))
        if not close or genes[2] != len(positive):
            raise ValueError(
                f"AMG gene table and result_summary abundance disagree for {scaffold}: the gene table "
                f"(abundance_policy {policy}) has max_tpm {genes[0]:g}, mean_tpm {genes[1]:g} and "
                f"{genes[2]:g} positive samples, result_summary's abundance {summary[0]:g}, {summary[1]:g} "
                f"and {len(positive)}. The AMG tables take detection from the matrix amg_evidence read: bind "
                "result_summary.imports to that matrix (CFG020, docs/usage/errors.md)"
            )
        named = sorted({sample for sample in (row.get("positive_samples") or "").split(";") if sample})
        if by_sample and named != positive:
            raise ValueError(
                f"AMG gene table and result_summary abundance disagree for {scaffold}: the gene table "
                f"(abundance_policy {policy}) has TPM above 0 in {';'.join(named) or 'no sample'}, "
                f"result_summary's abundance in {';'.join(positive) or 'no sample'}. The AMG tables take "
                "detection from the matrix amg_evidence read: bind result_summary.imports to that matrix "
                "(CFG020, docs/usage/errors.md)"
            )
    return PER_SAMPLE if by_sample else AGGREGATE_ONLY


def add_check_column(path, check):
    """Append ``abundance_check`` (after ``abundance_policy``) to an AMG table, every row the same value."""
    with path.open(newline="") as handle:
        columns = next(csv.reader(handle, delimiter="\t"))
    records = rows(path)
    for record in records:
        record["abundance_check"] = check
    ext.write_tsv(path, records, columns + ["abundance_check"])


def compatibility_report(
    mode, annotation, abundance_rows, state, sources, out, *, amg, dram=None, window=2, host_consensus=None
):
    """Write the legacy AMG extension deliverables from their previous inputs.

    Only this compatibility entry may ask the old host table writer to supply its
    established consensus. The standalone rule requires already saved consensus.
    """
    if mode not in MODES:
        raise ValueError(f"Unknown AMG report mode {mode!r}")
    sources = {name: source_state(word) for name, word in sources.items()}
    has_abundance = source_state(state.get("abundance")) == COMPLETED
    if mode in {"amg-context", "amg-summary"} and not has_abundance:
        raise ValueError("Selected branch requires observed abundance")
    if (
        mode == "amg-host"
        and host_consensus is None
        and not any(sources.get(tool) in OBSERVED for tool in ("iphop", "phabox", "imgvr", "crispropendb"))
    ):
        raise ValueError("Host evidence requires an observed prediction source")
    if window < 1:
        raise ValueError("AMG neighbor window must be positive")
    if amg is None:
        raise ValueError("AMG summary requires saved gene evidence")
    if mode == "amg-context" and dram is None:
        raise ValueError("AMG context requires DRAM-v and AMG gene evidence")
    ann = ext.annotation_index(annotation)
    abund = ext.abundance_index(abundance_rows, ann)
    if any(not (row.get("scaffold") or "").strip() or row["scaffold"].strip() not in ann for row in amg):
        raise ValueError("AMG scaffold absent from catalog annotation")
    if mode == "amg-context":
        check_amg_coordinates(amg, dram)
    check = check_amg_abundance(amg, abundance_rows) if has_abundance else NOT_CHECKED
    status_name = mode + "_status.json"
    with stage_report(Path(out), status_name) as stage:
        extra = {}

        if mode == "amg-context":
            build_amg_context(amg, dram, abund, stage, window)
            path = stage / "amg_carrier_abundance.tsv"
            with path.open(newline="") as handle:
                columns = next(csv.reader(handle, delimiter="\t"))
            records = rows(path)
            policy = amg_tables.amg_abundance_policy(amg)
            for record in records:
                record["abundance_policy"] = policy
                record["abundance_check"] = check
            ext.write_tsv(path, records, columns + ["abundance_policy", "abundance_check"])
        elif mode == "amg-summary":
            with tempfile.TemporaryDirectory(dir=stage) as temp:
                work = Path(temp)
                extra = amg_tables.summarize_amg(amg, abundance_rows, annotation, work)
                shutil.copyfile(work / "amg_risk.tsv", stage / "amg_tier_summary.tsv")
                shutil.copyfile(work / "amg_ko_summary.tsv", stage / "amg_ko_summary.tsv")
            for name in ("amg_tier_summary.tsv", "amg_ko_summary.tsv"):
                add_check_column(stage / name, check)
        else:
            if host_consensus is None:
                with tempfile.TemporaryDirectory(dir=stage) as temp:
                    # Compatibility only. No native tool or result-summary program is invoked.
                    branch.write_evidence_tables(annotation, abundance_rows, Path(temp))
                    host_consensus = rows(Path(temp) / "host_consensus.tsv")
            amg_tables.summarize_amg_hosts(amg, host_consensus, stage)
            add_check_column(stage / "amg_host_summary.tsv", check)
        extra["abundance_check"] = check

        (stage / status_name).write_text(
            json.dumps(
                {
                    "state": EMPTY_CANDIDATES
                    if source_state(state.get("state")) == EMPTY_CANDIDATES
                    else COMPLETED,
                    "source_states": sources,
                    "interpretation": "descriptive computational evidence; no infection, expression or activity established",
                    **extra,
                },
                indent=2,
            )
            + "\n"
        )


def typed_abundance(files):
    """Read the already committed TPM member and its representative and sample axes."""
    if not isinstance(files, dict) or "manifest" not in files:
        raise ValueError("AMG abundance needs a digest-bearing abundance-set manifest")
    schema = schema_registry(ROOT / "schemas")["abundance_set@1"]
    manifest = Path(files["manifest"])
    tables, validated = read_product(manifest, schema)
    if len(files) > 1:
        bound = {role: Path(value).resolve() for role, value in files.items() if role != "manifest"}
        if bound != dict(zip(schema["members"], validated[1:])):
            raise ValueError("Bound abundance files do not match the bundle manifest")
    tpm = tables["tpm"]
    samples = [column for column in tpm[0] if column != "vOTU"] if tpm else []
    annotation = [{"votu": row["vOTU"]} for row in tpm]
    abundance = [
        {"votu": row["vOTU"], "sample_id": sample, "tpm": str(row[sample])}
        for row in tpm
        for sample in samples
    ]
    return annotation, abundance


def saved_hosts(path, annotation):
    consensus = rows(path, ("votu", "candidate_host_consensus", "consensus_status"))
    valid = {row["votu"].strip() for row in annotation}
    observed = [row["votu"] for row in consensus]
    if set(observed) - valid or len(set(observed)) != len(observed):
        raise ValueError("Saved host consensus has unknown or duplicate representative IDs")
    return consensus


def parser():
    root = argparse.ArgumentParser(description=__doc__)
    modes = root.add_subparsers(dest="mode", required=True)
    for label, mode in (("context", "amg-context"), ("tiers", "amg-summary"), ("hosts", "amg-host")):
        command = modes.add_parser(label)
        command.set_defaults(legacy_mode=mode)
        command.add_argument("--amg", type=Path, required=True)
        command.add_argument("--outdir", type=Path, required=True)
        inputs = command.add_mutually_exclusive_group(required=True)
        inputs.add_argument("--annotation", type=Path)
        inputs.add_argument("--abundance-set", type=json.loads)
        for field in ("abundance", "summary-status", "sources"):
            command.add_argument(f"--{field}", type=Path)
        if label == "context":
            command.add_argument("--dramv", type=Path, required=True)
            command.add_argument("--window", type=int, default=2)
        if label == "hosts":
            command.add_argument("--host-consensus", type=Path, required=True)
    return root


def main():
    p = parser()
    a = p.parse_args()
    legacy_inputs = (a.abundance, a.summary_status, a.sources)
    if a.annotation is not None:
        if not all(legacy_inputs):
            p.error("Compatibility inputs need the annotation, long abundance, status and sources files")
        annotation, abundance = rows(a.annotation, ("votu",)), rows(a.abundance)
        state = json.loads(a.summary_status.read_text())
        sources = {row["source"]: row["state"] for row in rows(a.sources, ("source", "state"))}
    else:
        if any(legacy_inputs):
            p.error("Do not mix saved compatibility metadata and a typed abundance set")
        annotation, abundance = typed_abundance(a.abundance_set)
        state = {"state": COMPLETED if annotation else EMPTY_CANDIDATES, "abundance": COMPLETED}
        sources = {"abundance": COMPLETED}
    amg = rows(a.amg, GENE_COLUMNS[a.legacy_mode])
    dram = (
        rows(a.dramv, ("scaffold", "gene_position", "start_position", "end_position"))
        if a.mode == "context"
        else None
    )
    consensus = saved_hosts(a.host_consensus, annotation) if a.mode == "hosts" else None
    if consensus is not None and a.annotation is None:
        sources["host_consensus"] = COMPLETED
    compatibility_report(
        a.legacy_mode,
        annotation,
        abundance,
        state,
        sources,
        a.outdir,
        amg=amg,
        dram=dram,
        window=getattr(a, "window", 2),
        host_consensus=consensus,
    )


if __name__ == "__main__":
    main()
