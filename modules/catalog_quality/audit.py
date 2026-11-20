"""Audit checks over the module’s recorded outputs."""

from __future__ import annotations

from pathlib import Path
from control.audit import Finding, read_tsv, relative, tpm_shares


def provirus_votus(run: Path) -> tuple[set[str], int, str] | None:
    """Provirus vOTUs, how many vOTUs had a CheckV row, and the source; None without CheckV output."""
    catalog = run / "results/catalog_quality/quality_summary.tsv"
    rows = read_tsv(catalog)
    if rows is not None:
        return (
            {row["contig_id"] for row in rows if row["provirus"] == "Yes"},
            len(rows),
            relative(run, catalog),
        )
    members = read_tsv(run / "results/viral_catalog/members.tsv")
    membership = read_tsv(run / "results/viral_catalog/membership.tsv")
    if members is None or membership is None:
        return None
    representatives = {row["representative_id"] for row in membership}
    origin = {row["joint_id"]: (row["sample_id"], row["original_id"]) for row in members}
    per_sample: dict[str, dict[str, str]] = {}
    proviruses, seen = set(), 0
    for votu in sorted(representatives):
        if votu not in origin:
            continue
        sample, original = origin[votu]
        if sample not in per_sample:
            table = read_tsv(run / f"results/viral_quality/{sample}/quality_summary.tsv") or []
            per_sample[sample] = {row["contig_id"]: row["provirus"] for row in table}
        if original in per_sample[sample]:
            seen += 1
            if per_sample[sample][original] == "Yes":
                proviruses.add(votu)
    if not seen:
        return None
    return (
        proviruses,
        seen,
        "results/viral_quality/<sample>/quality_summary.tsv via results/viral_catalog/members.tsv",
    )


def prophage_reads(run: Path, context: dict) -> Finding:
    claims = ["catalog.proviruses", "abundance.prophage_reads"]
    if context.get("assay") == "virome":
        return Finding(
            "prophage_reads",
            "ok",
            "virome (particle-enriched) assay: reads of integrated prophages are not expected to dominate",
            {"assay": "virome"},
            claims=claims,
        )
    found = provirus_votus(run)
    if found is None:
        return Finding(
            "prophage_reads",
            "not_assessed",
            "no CheckV provirus calls for the vOTUs (catalog_quality or viral_quality output missing)",
            {"assay": context.get("assay")},
            claims=claims,
        )
    proviruses, assessed, source = found
    evidence = {"assay": context.get("assay"), "source": source, "votus_assessed": assessed}
    evidence["provirus_votus"] = len(proviruses)
    tpm_shares(run, context, proviruses, evidence, "tpm_share_of_proviruses_by_sample")
    if not proviruses:
        return Finding(
            "prophage_reads", "ok", f"no provirus among {assessed} assessed vOTUs", evidence, claims=claims
        )
    return Finding(
        "prophage_reads",
        "flag",
        f"{len(proviruses)} of {assessed} assessed vOTUs are proviruses; in total-DNA data their reads also come "
        "from host genomes",
        evidence,
        "State that abundance of provirus vOTUs includes reads from host genomes carrying the prophage and "
        "is not a measure of free virus particles.",
        claims,
    )
