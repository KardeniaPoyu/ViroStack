"""Method reporting owned by the viral_annotation module."""

from control.methods import proteins_of_catalog


def paragraph(p, n, run, source_run=None):
    tools = [name for name, on in p["tools"].items() if on]
    parts = []
    if "genomad" in tools:
        parts.append(
            f"{n('genomad')} (end-to-end workflow; its taxonomy and aggregated chromosome, plasmid and virus "
            "scores were kept)"
        )
    if "phabox" in tools:
        parts.append(
            f"{n('phabox')} (PhaBOX2 end_to_end task with --skip Y, contigs of at least "
            f"{p['phabox_min_length_bp']} bp)"
        )
    if "imgvr" in tools:
        parts.append(
            f"{n('blast')} blastn against IMG/VR (at most {p['imgvr_max_targets']} target sequences per query, "
            f"E-value at most {p['imgvr_evalue']:g}; tabular output with the alignment trace-back string btop)"
        )
    if "eggnog" in tools:
        parts.append(f"{n('eggnog')} in DIAMOND mode on {proteins_of_catalog(n, run)}")
    if "dramv" in tools:
        parts.append(f"{n('dram')} (contigs of at least {p['dramv_min_length_bp']} bp)")
    text = (
        "The vOTU representatives were annotated with "
        + "; ".join(parts)
        + ". The native output of each tool was kept; no consensus was formed between tools."
    )
    if "dramv" in tools and p["dramv_context"]:
        text += (
            f" For auxiliary-gene context, {n('virsorter2')} was run separately on representatives of at least "
            f"{p['context_min_length_bp']} bp to prepare DRAM-v input; representatives whose complete sequence "
            "occurred exactly once in that output were annotated again by DRAM-v with this context, and these "
            "annotations replaced the ordinary ones for those representatives."
        )
    elif "dramv" in tools:
        text += " DRAM-v ran without VirSorter2 context input."
    if "dramv" in tools:
        text += (
            " The DRAM-v auxiliary flags for cell-entry CAZymes (A) and transposons (T), which DRAM 1.4.6 does "
            "not set, were re-derived from DRAM's own rules (T on every gene of a sequence that carries a "
            "transposon gene); flags were only added, never removed."
        )
    return text


def tools(p, run=None):
    genes = ["prodigal"] if run is None or run.predicts_proteins() else []
    mapping = {
        "genomad": ["genomad"],
        "phabox": ["phabox"],
        "imgvr": ["blast"],
        "eggnog": genes + ["eggnog", "diamond"],
        "dramv": (["virsorter2"] if p.get("dramv_context") else []) + ["dram"],
    }
    return [
        tool
        for name in [name for name, on in (p.get("tools") or {}).items() if on]
        for tool in mapping.get(name, [])
    ]
