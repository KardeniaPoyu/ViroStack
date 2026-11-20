"""Methods and tool choices recorded by the host_filter module."""


def paragraph(p, n, run, source_run=None):
    return (
        f"Reads were aligned to the host reference with {n('bwa')}; only pairs in which neither mate aligned "
        f"were kept ({n('samtools')})."
    )


def tools(p, run=None):
    return ["bwa", "samtools"]
