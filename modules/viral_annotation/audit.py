"""Audit checks over the module’s recorded outputs."""

from __future__ import annotations

from pathlib import Path
from control.audit import Finding, read_tsv, relative
from lib.states import DISABLED, EMPTY_CANDIDATES, public_state

UNCLASSIFIED_FLAG = 0.5


def unclassified_fraction(run: Path, context: dict) -> Finding:
    path = run / "results/result_summary/annotation.tsv"
    rows = read_tsv(path)
    claims = ["catalog.taxonomy"]
    # State words: lib/states.py (disabled, empty_candidates); a run before 2026-11-20 wrote not_run and
    # no_candidates, which public_state translates.
    state = rows[0].get("genomad_state") if rows else None
    if not rows or "genomad_lineage" not in rows[0] or state is None or public_state(state) == DISABLED:
        return Finding(
            "unclassified_fraction",
            "not_assessed",
            "no geNomAD lineages in result_summary (result_summary or geNomAD did not run)",
            {"missing": relative(run, path)},
            claims=claims,
        )
    ran = [row for row in rows if public_state(row["genomad_state"]) != EMPTY_CANDIDATES]
    unclassified = [
        row
        for row in ran
        if not row["genomad_lineage"].strip() or row["genomad_lineage"].strip() == "Unclassified"
    ]
    share = len(unclassified) / len(ran) if ran else 0.0
    evidence = {"source": relative(run, path), "votus": len(ran), "unclassified": len(unclassified)}
    state = "flag" if share >= UNCLASSIFIED_FLAG else "caveat"
    return Finding(
        "unclassified_fraction",
        state,
        f"{len(unclassified)} of {len(ran)} vOTUs ({share:.1%}) have no geNomAD lineage",
        evidence,
        f"Report that {share:.0%} of vOTUs could not be assigned a lineage; do not describe them as novel taxa "
        "on that basis.",
        claims,
    )
