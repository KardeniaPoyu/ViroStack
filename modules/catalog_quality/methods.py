"""Methods and tool choices recorded by the catalog_quality module."""


def paragraph(p, n, run, source_run=None):
    return (
        f"The vOTU representatives were assessed with {n('checkv')} (end_to_end) for completeness, "
        "contamination and quality tier."
    )


def tools(p, run=None):
    return ["checkv"]
