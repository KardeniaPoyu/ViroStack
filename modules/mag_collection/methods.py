"""Methods and tool choices recorded by the mag_collection module."""


def paragraph(p, n, run, source_run=None):
    if p["mode"] == "selected":
        return (
            "Selected MAGs and their quality tables from earlier focus-sample runs, listed in a manifest, were "
            "pooled unchanged; each genome's SHA-256 checksum was compared with the one its quality table recorded."
        )
    return (
        "Candidate bins and their contig maps from earlier focus-sample runs, listed in a manifest, were pooled "
        "unchanged for quality assessment; where an assembly was supplied, bin contigs were checked to occur in "
        "it."
    )
