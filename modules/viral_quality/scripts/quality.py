"""Run CheckV and retain its cleaned/proviral sequences with explicit decisions.

Every viral region CheckV cuts from a parent (``proviruses.fna``; one region or several) goes through
CheckV a second time (same database), so each region has a quality row of its own and the selection
reads that row, not the parent's (whose contamination is the parent's host share). A region the second
pass still calls a provirus is kept as the first pass cut it and flagged (``proviral_in_rerun``); it is
not cut again. A sequence without host region keeps its own first-pass row. Without any region the
second pass does not run and its table is header-only.
"""

from __future__ import annotations

import sys as _owner_sys
from pathlib import Path as _OwnerPath

_SOURCE_CONTEXT = _OwnerPath(__file__).resolve().parents[3] / "workflow/scripts/catalogs/quality.py"
_owner_sys.path.insert(0, str(_SOURCE_CONTEXT.parent))

import argparse, csv, json
from pathlib import Path
from types import SimpleNamespace
from common import fasta, table, write_fasta, run, attempt, status, copy, tool_input
from checkv_policy import checkv_records, classify, is_number, norm, region_quality
from lib.candidate_sources import read_imported_support

DECISION_FIELDS = [
    "contig_id",
    "parent_contig_id",
    "length",
    "source_tools",
    "source_fasta",
    "coordinates",
    "quality_evidence_scope",
    "multi_tool",
    "checkv_quality",
    "completeness",
    "contamination",
    "viral_genes",
    "host_genes",
    "checkv_file",
    "community_decision",
    "genome_quality_decision",
    "reason",
    "region_start",
    "region_end",
    "contamination_known",
    "exact_tool_count",
    "overlap_tool_count",
    "proviral_in_rerun",
]


QUALITY_SETTINGS = (
    "community_min_length",
    "genome_min_length",
    "community_max_contamination",
    "genome_max_contamination",
    "allow_complete_below_length",
    "min_viral_genes",
    "genome_min_quality",
)


def tool_counts(rows):
    """Per candidate: tools of ``source_tools`` (the exact-sequence support ``multi_tool`` reads) and
    viral_detection's ``overlap_tool_count``, NA in a provenance table without that column."""
    counts = {}
    for row in rows:
        tools = {tool.strip() for tool in row["source_tools"].split(",") if tool.strip()}
        counts[row["candidate_id"]] = (len(tools), row.get("overlap_tool_count") or "NA")
    return counts


def header(path):
    with Path(path).open(newline="") as handle:
        return next(csv.reader(handle, delimiter="\t"))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input", required=True)
    provenance = p.add_mutually_exclusive_group()
    provenance.add_argument("--provenance")
    provenance.add_argument(
        "--imported-provenance", help="use exact caller support with verified sequence hashes"
    )
    p.add_argument("--database", required=True)
    p.add_argument("--output", required=True)
    p.add_argument("--work", required=True)
    p.add_argument("--log", required=True)
    p.add_argument("--threads", type=int, default=4)
    p.add_argument("--settings", required=True)
    a = p.parse_args()
    settings = json.loads(a.settings)
    out = Path(a.output)
    records = fasta(a.input)
    input_sequences = {name: sequence for name, _, sequence in records}
    evidence = {}
    if a.imported_provenance:
        source_rows, receipt = read_imported_support(a.imported_provenance, input_sequences)
        evidence["imported_candidate_support"] = receipt
    out.mkdir(parents=True, exist_ok=True)
    if not records:
        for name in ("community.fna", "genome_quality.fna", "uncertain.fna", "viruses.fna", "proviruses.fna"):
            write_fasta(out / name, [])
        for name in ("quality_summary.tsv", "region_quality_summary.tsv"):
            table(out / name, ["contig_id", "checkv_quality", "completeness", "contamination"], [])
        table(out / "decisions.tsv", DECISION_FIELDS, [])
        status(out / "status.json", "empty_candidates", input_count=0, **evidence)
        return
    work = attempt(a.work)
    native = work / "checkv"
    query = tool_input(a.input, work / "input.fna")
    run(["checkv", "end_to_end", query, native, "-d", a.database, "-t", a.threads], a.log)
    with (native / "quality_summary.tsv").open() as h:
        raw = list(csv.DictReader(h, delimiter="\t"))
    quality = {r["contig_id"]: r for r in raw}
    if len(raw) != len(quality) or quality.keys() != input_sequences.keys():
        raise ValueError("CheckV quality rows do not match input sequence IDs")
    sources = {r[0]: "external" for r in records}
    counts = {r[0]: ("NA", "NA") for r in records}
    if a.provenance:
        with Path(a.provenance).open() as h:
            source_rows = list(csv.DictReader(h, delimiter="\t"))
    if a.provenance or a.imported_provenance:
        sources = {r["candidate_id"]: r["source_tools"] for r in source_rows}
        counts = tool_counts(source_rows)
        if len(sources) != len(source_rows) or set(sources) != set(quality):
            raise ValueError("Caller provenance does not match CheckV input")
    params = SimpleNamespace(**{name: settings[name] for name in QUALITY_SETTINGS})
    if "community_min_exact_callers" in settings:
        params.community_min_exact_callers = settings["community_min_exact_callers"]
    checkv = checkv_records(native, quality, sources, input_sequences)
    # Second CheckV pass: one quality row per viral region cut from a parent, single regions included.
    regions = [record for record in checkv if record["coordinates"]]
    region_native = native.parent / "checkv_regions"
    region_rows = {}
    if regions:
        region_input = native.parent / "regions.fna"
        write_fasta(region_input, [(record["name"], record["sequence"]) for record in regions])
        run(
            ["checkv", "end_to_end", region_input, region_native, "-d", a.database, "-t", a.threads],
            a.log,
        )
        region_rows = region_quality(region_native / "quality_summary.tsv", [r["name"] for r in regions])
        copy(region_native / "quality_summary.tsv", out / "region_quality_summary.tsv")
    else:
        table(out / "region_quality_summary.tsv", header(native / "quality_summary.tsv"), [])
    tiers = {"community": [], "genome_quality": [], "uncertain": []}
    audit = []
    for record in checkv:
        name, parent, seq = record["name"], record["parent_id"], record["sequence"]
        if name in region_rows:
            row, scope, checkv_file = region_rows[name], "region_checkv_rerun", region_native
            # true when the second pass still calls the region a provirus (a host flank in it); the
            # region is kept as the first pass cut it and is not cut again (B4-D16 item 5).
            proviral = str(norm(row.get("provirus")) == "yes").lower()
        else:
            row, scope, checkv_file, proviral = quality[parent], "contig", native, "NA"
        community, genome, q, contam, viral, host, multi, reason = classify(seq, row, sources[parent], params)
        tiers["community" if community else "uncertain"].append((name, seq))
        if genome:
            tiers["genome_quality"].append((name, seq))
        audit.append(
            dict(
                contig_id=name,
                parent_contig_id=parent,
                length=len(seq),
                source_tools=sources[parent],
                source_fasta=record["sequence_file"],
                coordinates=record["coordinates"],
                quality_evidence_scope=scope,
                multi_tool=str(multi).lower(),
                checkv_quality=q,
                completeness=row.get("completeness", ""),
                contamination=contam,
                viral_genes=viral,
                host_genes=host,
                checkv_file=str(checkv_file / "quality_summary.tsv"),
                community_decision="keep" if community else "exclude",
                genome_quality_decision="keep" if genome else "exclude",
                reason=reason,
                region_start=record["region_start"],
                region_end=record["region_end"],
                # CheckV writes NA when it cannot estimate contamination; the thresholds read it as 0.
                contamination_known=str(is_number(row.get("contamination"))).lower(),
                exact_tool_count=counts[parent][0],
                overlap_tool_count=counts[parent][1],
                proviral_in_rerun=proviral,
            )
        )
    for name, values in tiers.items():
        write_fasta(out / (name + ".fna"), values)
    for name in ("quality_summary.tsv", "viruses.fna", "proviruses.fna"):
        copy(native / name, out / name)
    table(out / "decisions.tsv", DECISION_FIELDS, audit)
    unknown = [row for row in audit if row["contamination_known"] == "false"]
    status(
        out / "status.json",
        "completed" if tiers["community"] else "filtered_all",
        policy="evidence_tiers",
        input_count=len(records),
        retained_count=len(tiers["community"]),
        native_output=str(native),
        region_parents=len({record["parent_id"] for record in regions}),
        multi_region_parents=len({record["parent_id"] for record in regions if record["region_count"] > 1}),
        region_records=len(regions),
        region_native_output=str(region_native) if regions else None,
        regions_proviral_in_rerun=sum(row["proviral_in_rerun"] == "true" for row in audit),
        contamination_unknown=len(unknown),
        contamination_unknown_in_community=sum(row["community_decision"] == "keep" for row in unknown),
        **evidence,
    )


if __name__ == "__main__":
    main()
