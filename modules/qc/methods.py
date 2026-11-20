"""Methods and tool choices recorded by the qc module."""


def paragraph(p, n, run, source_run=None):
    return (
        f"Reads were trimmed and filtered with {n('fastp')} (minimum length {p['min_length_bp']} bp, "
        f"qualified base quality Phred {p['qualified_quality_phred']}, at most {p['n_base_limit']} N bases per read)."
    )


def tools(p, run=None):
    return ["fastp"]
