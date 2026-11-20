"""Methods and tool choices recorded by the mag_binning module."""

from control.methods import listing


def paragraph(p, n, run, source_run=None):
    if p["method"] == "samplewise":
        reference = (
            f"Contigs of at least {p['min_contig_bp']} bp from the assembly of sample {p['focus_sample']} formed "
            f"the binning reference, with coverage from samples {listing(p['coverage_samples'])}"
        )
    else:
        reference = (
            f"Contigs of at least {p['min_contig_bp']} bp from all assemblies were pooled into one binning "
            "reference, keeping one copy of identical sequences (an exact-sequence union, not a co-assembly)"
        )
    # Unset CONCOCT values keep CONCOCT's own defaults.
    concoct = [f"{value} {name}" for name, value in p["concoct"].items() if value is not None]
    text = (
        f"{reference}. {run.reads().capitalize()} were mapped to it with {n('bwa')} and sorted with "
        f"{n('samtools')}; contig depths from jgi_summarize_bam_contig_depths were used for binning with "
        f"{n('metabat2')} (minimum contig {p['min_contig_bp']} bp), {n('concoct')} (contigs cut into 10 kb "
        "pieces" + (f"; {', '.join(concoct)}" if concoct else "") + f") and {n('maxbin2')} (minimum contig "
        f"{p['min_contig_bp']} bp). The three bin sets were combined with {n('dastool')} (DIAMOND search "
        "engine)."
    )
    if p["refinem_audit"]:
        text += f" {n('refinem')} scaffold statistics and outliers were recorded for audit; no contig was removed."
    return text


def tools(p, run=None):
    return ["bwa", "samtools", "metabat2", "concoct", "maxbin2", "dastool", "diamond"] + (
        ["refinem"] if p.get("refinem_audit") else []
    )
