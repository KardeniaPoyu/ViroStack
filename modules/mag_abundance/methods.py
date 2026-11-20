"""Methods and tool choices recorded by the mag_abundance module."""

from control.methods import listing


COVERM_GENOME_UNITS = {
    "relative_abundance": "relative abundance in percent (defined below)",
    "mean": "mean coverage as the average number of aligned reads over each position of the genome",
    "covered_fraction": "covered fraction as the fraction of the genome covered by at least one read (0 to 1)",
}


def paragraph(p, n, run, source_run=None):
    reference = (
        "the representative MAGs of mag_catalog (one genome per dRep secondary cluster)"
        if run.enabled("mag_catalog")
        else "the MAGs supplied as inputs.mags"
    )
    text = (
        f"Per sample, {run.reads()} were mapped as pairs to a reference set of {reference} with {n('coverm')} "
        f"genome, reporting {listing([method.replace('_', ' ') for method in p['methods']])}. CoverM's default "
        "thresholds were kept: no minimum read identity or aligned fraction, and a MAG with less than 10% of its "
        "length covered by reads was given zero coverage. Units: "
        + "; ".join(COVERM_GENOME_UNITS[method] for method in p["methods"])
        + "."
    )
    if "relative_abundance" in p["methods"]:
        text += (
            " CoverM's relative abundance of a MAG is its mean coverage divided by the sum of the mean coverages "
            "of all MAGs in the reference set, multiplied by the percentage of the sample's reads that CoverM "
            "counted as mapped to that set (Aroney et al. 2025, CoverM; citation key coverm). CoverM's own "
            "`unmapped` row is the remaining percentage of reads, so the MAG values and `unmapped` sum to 100% "
            "per sample. The value is a coverage share scaled by the fraction of reads the reference set "
            "recruited, not a read proportion; it assumes that genomes outside the set are of similar size and "
            "that the MAGs are complete and uncontaminated."
        )
    return text + " MAG abundance is not a cell count."


def tools(p, run=None):
    return ["coverm"]
