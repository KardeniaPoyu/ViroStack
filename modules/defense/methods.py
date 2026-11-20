"""Method reporting owned by the defense module."""

from control.methods import proteins_of_catalog


def paragraph(p, n, run, source_run=None):
    target = (
        f"the {proteins_of_catalog(n, run)}"
        if p["target"] == "viruses"
        else "the MAG protein files listed in the manifest"
    )
    anti = " and anti-defense" if p["antidefense"] else ""
    return (
        f"Defense{anti} systems were predicted with {n('defensefinder')} in {target}. These are predicted "
        "systems, not measured activity."
    )


def tools(p, run=None):
    genes = ["prodigal"] if run is None or run.predicts_proteins() else []
    return (genes if p.get("target") == "viruses" else []) + ["defensefinder"]
