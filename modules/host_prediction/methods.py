"""Method reporting owned by the host_prediction module."""


def paragraph(p, n, run, source_run=None):
    mode = p["mode"]
    trees = (
        f"GTDB trees built with {n('gtdbtk')} de_novo_wf (GTDB release {p['gtdb_release']})"
        if p["build_trees"]
        else "supplied GTDB trees"
    )
    custom = f"a database extended with this study's MAGs by iPHoP add_to_db ({trees})"
    database = {
        "default": "the iPHoP host database",
        "custom": custom,
        "both": f"the iPHoP host database and, in a separate run, {custom}",
    }[mode]
    text = (
        f"Prokaryotic hosts of the vOTU representatives were predicted with {n('iphop')} (predict, --no_qc) "
        f"against {database}. Genus-level predictions at iPHoP's default minimum score of 90 were reported"
        + (
            "; for the extended database, genome-level predictions to the study's MAGs were reported too"
            if mode != "default"
            else ""
        )
        + "."
    )
    text += (
        " The representatives were predicted in batches of up to 1000 sequences, run side by side in groups of up "
        "to 16 threads (WIsH with at most 8 workers per group); one list of host genome contigs covered by at "
        "least half of any query sequence was built over all batches and used for every batch, so the batching "
        "does not change the predictions."
    )
    if mode == "both":
        text += " Predictions from the two databases were kept as separate evidence, not combined."
    if p["tool_evidence"]:
        text += " The native WiSH and RaFAH outputs of iPHoP were collected alongside."
    return text + " These are computational host associations, not evidence of infection."


def tools(p, run=None):
    custom = p.get("mode") in ("custom", "both") and p.get("build_trees")
    return ["iphop"] + (["gtdbtk"] if custom else [])
