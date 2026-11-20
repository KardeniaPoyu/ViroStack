"""Methods and tool choices recorded by the contamination_flags module."""


def paragraph(p, n, run, source_run=None):
    return (
        "Each vOTU representative was flagged likely bacterial when its geNomad chromosome score exceeded its "
        f"virus score, or when it carried at least {p['min_ribosomal_protein_genes']} ribosomal-protein genes "
        f"(DRAM-v genes whose {' or '.join(p['ribosomal_protein_columns'])} text matched "
        f"'{p['ribosomal_protein_pattern']}', case-sensitive), and plasmid-like when it was not likely "
        "bacterial and its plasmid score exceeded its virus score. A criterion without its source (no geNomad score or no DRAM-v "
        "row for the vOTU) was not applicable, and a flag depending on it was unresolved rather than false. "
        "The flags mark sequences; no vOTU was removed."
    )
