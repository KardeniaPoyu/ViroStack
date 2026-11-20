"""Method reporting owned by the viral_quality module."""

from pathlib import Path


def paragraph(p, n, run, source_run=None):
    imported_support = p.get("use_imported_candidate_support", False)
    native_support = not run.has_config or run.enabled("viral_detection")
    caller_minimum = p.get("community_min_exact_callers", 2)
    caller_text = ""
    if (native_support or imported_support) and caller_minimum:
        caller_text = (
            ", distinct support from more than one caller"
            if caller_minimum == 2
            else f", identical-sequence evidence from at least {caller_minimum} distinct callers"
        )
    evidence = (
        f", supported by at least {p['min_viral_genes']} viral genes{caller_text}, "
        "or CheckV medium quality or better"
        if p["min_viral_genes"]
        else ""
    )
    return (
        f"Candidates were assessed with {n('checkv')}. Community candidates were at least "
        f"{p['community_min_length']} bp long with contamination at most {p['community_max_contamination']}%{evidence}; "
        f"genome-quality candidates were at least {p['genome_min_length']} bp"
        + (" (or complete)" if p["allow_complete_below_length"] else "")
        + f", with contamination at most {p['genome_max_contamination']}% and CheckV quality {p['genome_min_quality']} or better. "
        + (
            "Proviruses were represented by their CheckV viral regions, and every region, also the only one "
            "of its sequence, was assessed again with CheckV and selected on its own estimates; a region that "
            "this second assessment still called a provirus was kept as first cut and flagged, not cut again. "
            if region_rerun_recorded(source_run) is not False
            else "Proviruses were represented by their CheckV viral regions. This run was made by a release "
            "before every region got its own second CheckV assessment (decision B4-D2): a sequence with a "
            "single viral region kept the CheckV estimates of the whole sequence; check that release's "
            "documentation for sequences with several regions. "
        )
        + (
            "Imported caller support was matched per sample and candidate and checked against sequence SHA-256. "
            if imported_support
            else ""
        )
        + "A candidate for which CheckV gave no contamination estimate was treated as having none."
    )


def tools(p, run=None):
    return ["checkv"]


def region_rerun_recorded(run: Path | None) -> bool | None:
    """Whether the run's viral_quality decisions come from the second CheckV pass for every region.

    Releases with decision B4-D2 write the column ``proviral_in_rerun`` into every
    ``results/viral_quality/SAMPLE/decisions.tsv``; earlier releases did not. None when the run has no
    such table yet (the draft then describes the configured method)."""
    if run is None:
        return None
    tables = sorted((run / "results/viral_quality").glob("*/decisions.tsv"))
    if not tables:
        return None
    for table in tables:
        with table.open() as handle:
            if "proviral_in_rerun" not in handle.readline().rstrip("\n").split("\t"):
                return False
    return True
