"""Methods and tool choices recorded by the gene_sharing module."""


def paragraph(p, n, run, source_run=None):
    return (
        f"Gene-sharing networks of the vOTU representatives with prokaryotic virus references of NCBI RefSeq "
        f"release 232 were built with {n('vcontact3')} (nucleotide input, --db-domain prokaryotes, "
        "--reduce-memory). Its taxonomic predictions from realm to genus were reported per rank as given: "
        "blank predictions as unassigned and multiple predictions as ambiguous."
    )


def tools(p, run=None):
    return ["vcontact3"]
