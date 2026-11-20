"""Methods and tool choices recorded by the mag_quality module."""


def paragraph(p, n, run, source_run=None):
    return (
        f"Candidate genomes were assessed with {n('checkm2')} (predict) and {n('gunc')} (maxCSS level). "
        f"Genomes with completeness at least {p['completeness']}% and contamination below {p['contamination']}% "
        "that passed GUNC were selected; those with completeness at least "
        f"{p['hq_completeness']}% and contamination below {p['hq_contamination']}% that passed GUNC were labelled "
        "high quality by marker genes (rRNA and tRNA genes were not assessed, so this is not MIMAG high quality)."
    )


def tools(p, run=None):
    return ["checkm2", "gunc"]
