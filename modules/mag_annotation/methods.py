"""Method reporting owned by the mag_annotation module."""

from control.methods import listing


def paragraph(p, n, run, source_run=None):
    tools = []
    if p["tools"]["eggnog"]:
        tools.append(n("eggnog"))
    if p["tools"]["kofam"]:
        tools.append(f"{n('kofamscan')} (exec_annotation with KOfam profiles, {n('hmmer')})")
    if p["databases"]:
        tools.append(
            f"{n('diamond')} blastp against {listing(list(p['databases']))} (best hit, identity at least 60%, query "
            "and subject coverage at least 70%, E-value at most 1e-5)"
        )
    if p.get("annotated_set") == "all_representatives":
        genomes, others = "every representative genome", ""
    else:
        genomes = "the representative genomes labelled high quality by marker genes"
        others = " Other representatives were not annotated."
    return (
        f"Genes of {genomes} were predicted with "
        f"{n('prodigal')} (single-genome mode)"
        + (f" and annotated with {listing(tools)}" if tools else "")
        + f".{others} Annotations describe genes carried, not their expression."
    )


def tools(p, run=None):
    tools = p.get("tools") or {}
    return (
        ["prodigal"]
        + (["eggnog"] if tools.get("eggnog") else [])
        + (["kofamscan", "hmmer"] if tools.get("kofam") else [])
        + (["diamond"] if p.get("databases") else [])
    )
