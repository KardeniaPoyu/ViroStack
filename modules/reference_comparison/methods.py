"""Methods and tool choices recorded by the reference_comparison module."""

from control.methods import listing


def paragraph(p, n, run, source_run=None):
    catalogs = [f"{entry['id']} ({entry['version']})" for entry in p["catalogs"]]
    against = listing(catalogs) if catalogs else "the configured reference catalogs"
    return (
        f"The vOTU representatives were compared with {against} by {n('blast')} blastn using all HSPs "
        f"(E-value at most {p['evalue']:g}): pair identity was weighted by alignment length and coverage was the "
        "union of aligned coordinates. A pair without overlapping HSPs, with at least "
        f"{p['identity_percent']:g}% identity over at least {p['shorter_coverage_percent']:g}% of the shorter "
        "sequence, marked the vOTU as matching a known species-like sequence; a vOTU without such a pair was not "
        "called new."
    )


def tools(p, run=None):
    return ["blast"]
