"""Run CheckV and retain its cleaned/proviral sequences with explicit decisions."""

from __future__ import annotations
import argparse, csv, json
from pathlib import Path
from types import SimpleNamespace
from common import fasta, table, write_fasta, run, attempt, status, copy
from checkv_policy import checkv_records, classify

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
]


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input", required=True)
    p.add_argument("--provenance")
    p.add_argument("--database", required=True)
    p.add_argument("--output", required=True)
    p.add_argument("--work", required=True)
    p.add_argument("--log", required=True)
    p.add_argument("--threads", type=int, default=4)
    p.add_argument("--settings", default="{}")
    a = p.parse_args()
    settings = json.loads(a.settings)
    out = Path(a.output)
    out.mkdir(parents=True, exist_ok=True)
    if settings.get("policy", "evidence_tiers") != "evidence_tiers":
        raise ValueError(
            "viral_quality.policy must use the source evidence_tiers policy; remove obsolete cleaned_length"
        )
    records = fasta(a.input)
    if not records:
        for name in ("community.fna", "genome_quality.fna", "uncertain.fna", "viruses.fna", "proviruses.fna"):
            write_fasta(out / name, [])
        table(
            out / "quality_summary.tsv", ["contig_id", "checkv_quality", "completeness", "contamination"], []
        )
        table(out / "decisions.tsv", DECISION_FIELDS, [])
        status(out / "status.json", "no_candidates", input_count=0)
        return
    native = attempt(a.work) / "checkv"
    run(["checkv", "end_to_end", a.input, native, "-d", a.database, "-t", a.threads], a.log)
    with (native / "quality_summary.tsv").open() as h:
        raw = list(csv.DictReader(h, delimiter="\t"))
    quality = {r["contig_id"]: r for r in raw}
    if len(raw) != len(quality) or set(quality) != {r[0] for r in records}:
        raise ValueError("CheckV quality rows do not match input sequence IDs")
    sources = {r[0]: "external" for r in records}
    if a.provenance:
        with Path(a.provenance).open() as h:
            source_rows = list(csv.DictReader(h, delimiter="\t"))
        sources = {r["candidate_id"]: r["source_tools"] for r in source_rows}
        if set(sources) != set(quality):
            raise ValueError("Caller provenance does not match CheckV input")
    defaults = dict(
        community_min_length=2000,
        genome_min_length=5000,
        community_max_contamination=100,
        genome_max_contamination=10,
        allow_complete_below_length=True,
        min_viral_genes=1,
        genome_min_quality="medium-quality",
    )
    defaults.update({k: v for k, v in settings.items() if k in defaults})
    params = SimpleNamespace(**defaults)
    tiers = {"community": [], "genome_quality": [], "uncertain": []}
    audit = []
    for record in checkv_records(native, quality, sources):
        name, parent, seq = record["name"], record["parent_id"], record["sequence"]
        community, genome, q, contam, viral, host, multi, reason = classify(
            seq, quality[parent], sources[parent], params
        )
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
                quality_evidence_scope="parent_single_region" if parent != name else "contig",
                multi_tool=str(multi).lower(),
                checkv_quality=q,
                completeness=quality[parent].get("completeness", ""),
                contamination=contam,
                viral_genes=viral,
                host_genes=host,
                checkv_file=str(native / "quality_summary.tsv"),
                community_decision="keep" if community else "exclude",
                genome_quality_decision="keep" if genome else "exclude",
                reason=reason,
            )
        )
    for name, values in tiers.items():
        write_fasta(out / (name + ".fna"), values)
    for name in ("quality_summary.tsv", "viruses.fna", "proviruses.fna"):
        copy(native / name, out / name)
    table(out / "decisions.tsv", DECISION_FIELDS, audit)
    status(
        out / "status.json",
        "succeeded" if tiers["community"] else "all_filtered",
        policy="evidence_tiers",
        input_count=len(records),
        retained_count=len(tiers["community"]),
        native_output=str(native),
    )


if __name__ == "__main__":
    main()
