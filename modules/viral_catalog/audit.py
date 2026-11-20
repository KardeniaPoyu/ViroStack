"""Audit checks over the module’s recorded outputs."""

from __future__ import annotations

from pathlib import Path
from control.audit import Finding, read_tsv, relative, tpm_shares


def non_viral_votus(run: Path, context: dict) -> Finding:
    path = run / "results/contamination_flags/votu_flags.tsv"
    rows = read_tsv(path)
    if rows is None:
        return Finding(
            "non_viral_votus",
            "not_assessed",
            "contamination_flags did not run; bacterial or plasmid-like vOTUs were not looked for",
            {"missing": relative(run, path)},
            claims=["catalog.candidates"],
        )
    bacterial = {row["votu"] for row in rows if row["likely_bacterial"] == "true"}
    plasmid = {row["votu"] for row in rows if row["plasmid_like"] == "true"}
    unresolved = {
        row["votu"] for row in rows if "unresolved" in (row["likely_bacterial"], row["plasmid_like"])
    }
    flagged = bacterial | plasmid
    evidence = {
        "source": relative(run, path),
        "votus": len(rows),
        "likely_bacterial": len(bacterial),
        "plasmid_like": len(plasmid),
        "unresolved": len(unresolved),
    }
    tpm_shares(run, context, flagged, evidence, "tpm_share_of_flagged_by_sample")
    if not flagged:
        return Finding(
            "non_viral_votus",
            "ok",
            f"no vOTU of {len(rows)} is flagged as likely bacterial or plasmid-like"
            + (f" ({len(unresolved)} unresolved)" if unresolved else ""),
            evidence,
            claims=["catalog.candidates"],
        )
    share = len(flagged) / len(rows)
    return Finding(
        "non_viral_votus",
        "flag",
        f"{len(flagged)} of {len(rows)} vOTUs ({share:.1%}) are flagged as likely bacterial or plasmid-like",
        evidence,
        "Report vOTU counts and abundance-based results with and without the flagged vOTUs, and state "
        f"that {len(flagged)} of {len(rows)} vOTUs were flagged as possible bacterial or plasmid sequences.",
        ["catalog.candidates"],
    )
