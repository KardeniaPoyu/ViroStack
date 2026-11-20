"""Methods and tool choices recorded by the reference_annotation module."""

from control.methods import NOTHING_SELECTED, proteins_of_catalog


def paragraph(p, n, run, source_run=None):
    texts = []
    if p["phrog_metadata"]["enabled"]:
        texts.append("A supplied PHROG annotation table was normalised; no similarity search was run.")
    if p["envhogdb_mmseqs"]["enabled"]:
        texts.append(
            f"The {proteins_of_catalog(n, run)} were searched against EnVhogDB with {n('mmseqs2')} easy-search, "
            "keeping the highest-scoring hit per protein."
        )
    if p["refseq_viral"]["enabled"]:
        refseq = p["refseq_viral"]
        proteins = "same proteins" if p["envhogdb_mmseqs"]["enabled"] else proteins_of_catalog(n, run)
        texts.append(
            f"The {proteins} were searched against RefSeq viral proteins with {n('diamond')} blastp (--sensitive, "
            f"best hit, E-value at most {refseq['evalue']:g}, identity at least {refseq['min_identity']}%, query "
            f"coverage at least {refseq['query_coverage']}% and subject coverage at least "
            f"{refseq['subject_coverage']}%)."
        )
    if p["ictv_join"]["enabled"]:
        texts.append(
            "A supplied ICTV taxonomy table was joined by an explicit key: rows with the identical key, else, "
            "for an accession, rows of the same accession without a version on one side or with another "
            "version; an ICTV cell listing several accessions (segments, separated by semicolons or commas, "
            "each with an optional segment label) was matched by each of them; every matching row was listed "
            "with the kind of match and the accession that matched."
        )
    if p["faprotax"]["enabled"]:
        source = (
            "the Kraken 2 taxonomy table"
            if p["faprotax"]["taxonomy_source"] == "kraken2"
            else "a supplied taxonomy table"
        )
        texts.append(
            f"Taxa of {source} were mapped to FAPROTAX functional groups with its collapse_table script."
        )
    return " ".join(texts) or NOTHING_SELECTED


def tools(p, run=None):
    genes = ["prodigal"] if run is None or run.predicts_proteins() else []
    envhog = (p.get("envhogdb_mmseqs") or {}).get("enabled")
    refseq = (p.get("refseq_viral") or {}).get("enabled")
    return (
        (genes if envhog or refseq else [])
        + (["mmseqs2"] if envhog else [])
        + (["diamond"] if refseq else [])
    )
