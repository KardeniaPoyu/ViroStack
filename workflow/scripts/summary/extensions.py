"""Guard and run source-derived virome summary branches on explicit evidence."""

import argparse, csv, json, math, shutil, sys, tempfile
from pathlib import Path
import source_extensions as ext
import source_branches as branch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from lib.states import COMPLETED, DISABLED, EMPTY_CANDIDATES, NO_HITS, public_state  # noqa: E402

# Source states of sources.tsv that mean the source was read: a table, a search without hits, or an empty
# catalog. The words are lib/states.py's (decision B5-D4); a table of an earlier release (succeeded,
# provided, not_run, no_candidates) is read through public_state.
OBSERVED = (COMPLETED, NO_HITS, EMPTY_CANDIDATES)
# How far the AMG gene table's detection was compared with result_summary's abundance (audit V44).
PER_SAMPLE, AGGREGATE_ONLY, NOT_CHECKED = "per_sample", "aggregate_only", "not_checked"


def rows(path, required=()):
    with Path(path).open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not reader.fieldnames:
            raise ValueError(f"Missing table header: {path}")
        missing = set(required) - set(reader.fieldnames)
        if missing:
            raise ValueError(f"Missing required columns in {path}: {sorted(missing)}")
        return list(reader)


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
    policy = branch.amg_abundance_policy(amg)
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


def source_state(value):
    """A sources.tsv or status.json state word in the public vocabulary (earlier words translated)."""
    return public_state(value or DISABLED)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--mode",
        required=True,
        choices=["taxonomy", "imgvr", "lifestyle", "host", "amg-context", "amg-summary", "amg-host"],
    )
    p.add_argument("--annotation", required=True)
    p.add_argument("--abundance", required=True)
    p.add_argument("--summary-status", required=True)
    p.add_argument("--sources", required=True)
    p.add_argument("--amg")
    p.add_argument("--dramv")
    p.add_argument("--output", required=True)
    p.add_argument("--identity", type=float, default=95.0)
    p.add_argument("--coverage", type=float, default=85.0)
    p.add_argument("--window", type=int, default=2)
    a = p.parse_args()
    state = json.loads(Path(a.summary_status).read_text())
    sources = {r["source"]: source_state(r["state"]) for r in rows(a.sources)}
    annotation = rows(a.annotation)
    abundance_rows = rows(a.abundance)
    has_abundance = source_state(state.get("abundance")) == COMPLETED
    needs_abundance = a.mode in {"taxonomy", "imgvr", "amg-context", "amg-summary"}
    if needs_abundance and not has_abundance:
        raise ValueError("Selected branch requires observed abundance")
    if a.mode == "taxonomy" and not any(sources.get(t) in OBSERVED for t in ("genomad", "phabox", "imgvr")):
        raise ValueError("Taxonomy composition requires a selected taxonomy source")
    if a.mode == "imgvr" and sources.get("imgvr") not in OBSERVED:
        raise ValueError("IMG/VR comparison requires an observed IMG/VR search")
    if a.mode == "lifestyle" and sources.get("phabox") not in OBSERVED:
        raise ValueError("Lifestyle evidence requires observed PhaBOX")
    if a.mode in {"host", "amg-host"} and not any(
        sources.get(t) in OBSERVED for t in ("iphop", "phabox", "imgvr", "crispropendb")
    ):
        raise ValueError("Host evidence requires an observed prediction source")
    if not (0 < a.identity <= 100 and 0 < a.coverage <= 100):
        raise ValueError("IMG/VR thresholds must be in (0,100]")
    if a.window < 1:
        raise ValueError("AMG neighbor window must be positive")
    ann = ext.annotation_index(annotation)
    abund = ext.abundance_index(abundance_rows, ann)
    out = Path(a.output)
    out.mkdir(parents=True, exist_ok=True)
    extra = {}
    if a.mode == "taxonomy":
        ext.build_taxonomy(ann, abund, out)
    elif a.mode == "imgvr":
        ext.build_novelty(ann, abund, out, a.identity, a.coverage / 100)
        path = out / "novelty_threshold_manifest.tsv"
        data = rows(path)
        data[0]["search_status"] = (
            "uses best upstream IMG/VR hit retained at >=70 percent identity by the source master table"
        )
        ext.write_tsv(path, data, list(data[0]))
    elif a.mode in {"lifestyle", "host", "amg-host"}:
        if a.mode == "amg-host" and not a.amg:
            raise ValueError("AMG-host summary requires AMG gene evidence")
        amg = rows(a.amg, ("scaffold", "evidence_tier", "amg_flags")) if a.amg else ()
        if a.mode == "amg-host" and any(
            not (r.get("scaffold") or "").strip() or r["scaffold"].strip() not in ann for r in amg
        ):
            raise ValueError("AMG scaffold absent from catalog annotation")
        check = NOT_CHECKED
        if a.mode == "amg-host" and has_abundance:
            check = check_amg_abundance(amg, abundance_rows)
        with tempfile.TemporaryDirectory(dir=out) as temp:
            work = Path(temp)
            branch.write_evidence_tables(annotation, abundance_rows, work, amg)
            files = {
                "lifestyle": ["lifestyle_tool_evidence.tsv", "lifestyle_consensus.tsv"],
                "host": ["host_evidence.tsv", "host_consensus.tsv", "host_sankey.tsv"],
                "amg-host": ["amg_host_summary.tsv"],
            }[a.mode]
            for name in files:
                shutil.copyfile(work / name, out / name)
        if a.mode == "amg-host":
            add_check_column(out / "amg_host_summary.tsv", check)
            extra["abundance_check"] = check
        if a.mode == "host":
            # Source labels one agreeing candidate as supported; expose how many
            # sources (tools, not records: audit V14) were available without implying
            # independent agreement.
            path = out / "host_consensus.tsv"
            records = rows(path)
            with path.open(newline="") as handle:
                columns = next(csv.reader(handle, delimiter="\t"))
            for record in records:
                count = int(record["source_count"])
                record["support_scope"] = (
                    "single_source" if count == 1 else "multiple_sources" if count > 1 else "no_candidate"
                )
            ext.write_tsv(path, records, columns + ["support_scope"])
            path = out / "host_sankey.tsv"
            records = rows(path)
            with path.open(newline="") as handle:
                columns = next(csv.reader(handle, delimiter="\t"))
            tax_observed = any(sources.get(tool, DISABLED) != DISABLED for tool in ("genomad", "phabox")) or (
                sources.get("imgvr", DISABLED) != DISABLED and sources.get("imgvr_metadata") == COMPLETED
            )
            for record in records:
                record["lifestyle_source_state"] = sources.get("phabox", DISABLED)
                record["taxonomy_source_state"] = COMPLETED if tax_observed else DISABLED
                if record["lifestyle_source_state"] == DISABLED:
                    record["lifestyle"] = ""
                if not tax_observed:
                    record["virus_family"] = ""
            ext.write_tsv(path, records, columns + ["lifestyle_source_state", "taxonomy_source_state"])
    elif a.mode == "amg-context":
        if not a.amg or not a.dramv:
            raise ValueError("AMG context requires DRAM-v and AMG gene evidence")
        amg = rows(
            a.amg,
            (
                "scaffold",
                "gene_position",
                "start_position",
                "end_position",
                "amg_flags",
                "evidence_tier",
                "review_reason",
            ),
        )
        dram = rows(a.dramv, ("scaffold", "gene_position", "start_position", "end_position"))
        if any((r.get("scaffold") or "") not in ann for r in amg):
            raise ValueError("AMG scaffold absent from catalog annotation")
        check_amg_coordinates(amg, dram)
        check = check_amg_abundance(amg, abundance_rows)
        ext.build_amg_context(amg, dram, abund, out, a.window)
        # The carrier TPM comes from the matrix the gene table names (checked above, B4-D6).
        path = out / "amg_carrier_abundance.tsv"
        with path.open(newline="") as handle:
            columns = next(csv.reader(handle, delimiter="\t"))
        records = rows(path)
        policy = branch.amg_abundance_policy(amg)
        for record in records:
            record["abundance_policy"] = policy
            record["abundance_check"] = check
        ext.write_tsv(path, records, columns + ["abundance_policy", "abundance_check"])
        extra["abundance_check"] = check
    else:
        if not a.amg:
            raise ValueError("AMG summary requires gene evidence")
        amg = rows(
            a.amg, ("scaffold", "amg_flags", "evidence_tier", "ko_id", "max_tpm", "mean_tpm", "sample_count")
        )
        if any((r.get("scaffold") or "") not in ann for r in amg):
            raise ValueError("AMG scaffold absent from catalog annotation")
        check = check_amg_abundance(amg, abundance_rows)
        with tempfile.TemporaryDirectory(dir=out) as temp:
            work = Path(temp)
            extra = branch.summarize_amg(amg, abundance_rows, annotation, work)
            shutil.copyfile(work / "amg_risk.tsv", out / "amg_tier_summary.tsv")
            shutil.copyfile(work / "amg_ko_summary.tsv", out / "amg_ko_summary.tsv")
        for name in ("amg_tier_summary.tsv", "amg_ko_summary.tsv"):
            add_check_column(out / name, check)
        extra["abundance_check"] = check
    (out / (a.mode + "_status.json")).write_text(
        json.dumps(
            {
                "state": (
                    EMPTY_CANDIDATES if source_state(state.get("state")) == EMPTY_CANDIDATES else COMPLETED
                ),
                "source_states": sources,
                "interpretation": "descriptive computational evidence; no infection, expression or activity established",
                **extra,
            },
            indent=2,
        )
        + "\n"
    )


if __name__ == "__main__":
    main()
