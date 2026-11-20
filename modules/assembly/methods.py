"""Methods and tool choices recorded by the assembly module."""


def paragraph(p, n, run, source_run=None):
    return (
        f"Each sample was assembled separately with {n('megahit')} (k-mer list {p['k_list']}, minimum k-mer "
        f"count {p['min_count']}, contigs of at least {p['min_contig_length_bp']} bp)."
    )


def tools(p, run=None):
    return ["megahit"]
