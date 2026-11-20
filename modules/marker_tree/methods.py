"""Methods and tool choices recorded by the marker_tree module."""

from control.methods import listing, proteins_of_catalog


def paragraph(p, n, run, source_run=None):
    families = (
        listing([entry["family"] for entry in p["families"]]) if p["families"] else "each configured family"
    )
    proteins = "the supplied proteins" if p["proteins"] else proteins_of_catalog(n, run)
    return (
        f"For {families}, curated homologs among {proteins} from CheckV Complete or High-quality vOTUs, of at "
        f"least 30 amino acids, were aligned with their references with {n('mafft')} (--auto); columns with more "
        f"than 50% gaps were removed and, with at least 30 sites left, a tree was inferred with {n('iqtree')} "
        "(model selected by ModelFinder, 1000 ultrafast bootstrap replicates, seed 20260909)."
    )


def tools(p, run=None):
    genes = ["prodigal"] if run is None or run.predicts_proteins() else []
    return ([] if p.get("proteins") else genes) + ["mafft", "iqtree"]
