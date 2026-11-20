from __future__ import annotations


def proteins_of_catalog(n, run: RunContext) -> str:
    if run.predicts_proteins():
        return f"proteins predicted from the vOTU representatives with {n('prodigal')} (metagenome mode)"
    return "the supplied protein file"
