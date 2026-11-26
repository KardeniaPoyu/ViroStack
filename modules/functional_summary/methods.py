"""Methods and tool choices recorded by the functional_summary module."""

from control.methods import NOTHING_SELECTED, tpm_source


def paragraph(p, n, run, source_run=None):
    texts = []
    if p["mge"]["enabled"]:
        texts.append(
            "Genes associated with mobile genetic elements were flagged in the flag-corrected DRAM-v annotations "
            "(DRAM-v transposon flag, KEGG orthologs K07483 to K07498 and K14059, or KEGG, Pfam or CAZy text "
            "containing 'transpos', 'integrase', 'recombinase' or 'insertion sequence') and summarised per vOTU with the "
            f"abundance of the carrying vOTUs ({tpm_source(p['mge']['abundance'], run)})."
        )
    if p["kegg"]["enabled"]:
        texts.append(
            "KEGG orthologs assigned to each vOTU by DRAM-v and eggNOG-mapper were mapped to KEGG pathways, "
            "modules and BRITE categories; per sample, each vOTU contributed its TPM and mapped reads once per "
            "category however many orthologs it carried. Categories overlap, so a vOTU in several categories "
            "was counted once in each; per-sample totals over all categories of a layer counted it once. "
            "Categories do not measure module completeness or activity."
            + (
                " vOTUs flagged as likely bacterial contributed no orthologs."
                if p["kegg"]["likely_bacterial_carriers"] == "exclude"
                else ""
            )
            + (
                f" TPM and mapped reads came from {tpm_source(p['kegg']['tpm'], run)} and its read-count matrix."
                if p["kegg"].get("tpm")
                else ""
            )
        )
    return " ".join(texts) or NOTHING_SELECTED
