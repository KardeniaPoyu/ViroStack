"""Methods and tool choices recorded by the euk_rrna module."""

from control.methods import percent


def paragraph(p, n, run, source_run=None):
    text = (
        f"Eukaryotic rRNA genes were predicted in each sample's contigs with {n('barrnap')} (--kingdom fun)."
    )
    if p["classify"]:
        text += (
            f" The 18S rRNA sequences were extracted with {n('seqkit')} and searched against SILVA SSU with "
            f"{n('blast')} megablast (E-value at most 1e-20, at most 10 targets). Per sequence, hits whose query "
            f"coordinates covered at least {percent(p['lca_min_query_coverage'])} of the query and with a bit score "
            f"of at least {percent(p['lca_bitscore_fraction'])} of the best such hit were kept, and their lowest "
            "common SILVA lineage was reported; a sequence with 10 targets whose weakest target still reached "
            "the bit-score cut-off was flagged, because targets beyond the cap could have changed its lineage."
        )
    return text


def tools(p, run=None):
    return ["barrnap"] + (["seqkit", "blast"] if p.get("classify") else [])
