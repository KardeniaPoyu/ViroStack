"""Methods and tool choices recorded by the amg_evidence module."""

from control.methods import tpm_source


def paragraph(p, n, run, source_run=None):
    flags = run.enabled("contamination_flags") or p["contamination_flags"]
    checkv = "a supplied CheckV quality summary" if p["quality_summary"] else "CheckV of catalog_quality"
    regions = p["checkv_contamination"] or (not p["quality_summary"] and run.enabled("catalog_quality"))
    text = (
        "Auxiliary metabolic gene (AMG) candidates were the genes with DRAM-v AMG flags (other than F alone) in "
        "the flag-corrected DRAM-v annotations of the vOTU representatives. A candidate was high confidence when "
        "DRAM-v assigned the metabolic flag M and none of the flags A, V, P or T, its auxiliary score was 1 to 3 "
        "and came from the exact-sequence VirSorter2 context, and its vOTU was CheckV Complete or High-quality "
        f"({checkv}) with contamination at most {p['max_contamination']:g}%"
        + (
            ", the gene not overlapping a host region that CheckV delimited on it, and contamination of 0 for a "
            "vOTU on which CheckV delimited none"
            if regions
            # B4-D8: without coordinates a gene on a vOTU with contamination above 0 may lie in a host flank.
            else ", and, without CheckV region coordinates, contamination of 0 (above 0 the gene could lie in "
            "a host flank)"
        )
        + ". All other candidates were labelled review, with the reasons recorded. Whether the vOTU had a TPM "
        f"above zero in at least one sample ({tpm_source(p['abundance'], run)}) was reported for each gene "
        "and did not change its tier."
    )
    if p["demote_likely_bacterial"]:
        text += " Genes on vOTUs flagged as likely bacterial could not be high confidence."
    if p["likely_bacterial_carriers"] == "exclude":
        text += " Genes on vOTUs flagged as likely bacterial were excluded from the AMG tables."
    text += (
        f" Genome context was reported without changing the tiers: whether a gene lies within "
        f"{p['contig_end_window_bp']} bp of a contig end, and whether one of the {p['mobile_gene_window']} "
        f"neighbouring genes on either side is a mobile-element gene (KEGG or Pfam text matching "
        f"'{p['mobile_gene_pattern']}', or DRAM-v transposon)"
        + ("; the contamination flags of the carrying vOTU were added." if flags else ".")
    )
    return text + " An AMG candidate is a gene carried on a viral sequence, not evidence of its expression."


def tools(p, run=None):
    return ["dram"]
