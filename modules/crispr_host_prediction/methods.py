"""Method reporting owned by the crispr_host_prediction module."""


def paragraph(p, n, run, source_run=None):
    return (
        f"Hosts of the vOTU representatives were also predicted with {n('crispropendb')} from matches to its "
        f"public CRISPR spacer database ({n('blast')} alignment mode, at most {p['mismatches']} spacer "
        "mismatches); native levels 1 to 3 assign a genus, level 4 a family or order. These are computational "
        "host associations from public spacers, not evidence of infection, and are not linked to this study's "
        "MAGs."
    )


def tools(p, run=None):
    return ["crispropendb", "blast"]
