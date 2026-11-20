"""Methods and tool choices recorded by the microbial_profiles module."""


def paragraph(p, n, run, source_run=None):
    tools = [name for name, on in p["tools"].items() if on]
    parts = []
    if "kraken2" in tools:
        parts.append(
            f"{n('kraken2')} (paired reads, confidence {p['kraken_confidence']}), with clade counts of read pairs at "
            f"rank {p['kraken_taxonomy_rank']} combined across samples and each sample's total of read pairs as "
            "the denominator"
        )
    if "metaphlan" in tools:
        # The rules refuse MetaPhlAn or HUMAnN without metaphlan_index, so a finished run names one.
        index = f", database index {p['metaphlan_index']}" if p["metaphlan_index"] else ""
        parts.append(f"{n('metaphlan')} (both mates as input{index})")
    if "humann" in tools:
        parts.append(
            f"{n('humann')} (mates concatenated into one input, with MetaPhlAn on the same index), giving gene "
            "families (RPK), pathway abundance and pathway coverage with their per-taxon strata"
        )
    return f"Microbial community profiles were computed from {run.reads()} with " + "; ".join(parts) + "."


def tools(p, run=None):
    tools = [name for name, on in (p.get("tools") or {}).items() if on]
    # HUMAnN runs MetaPhlAn for its taxonomic prescreen.
    return tools + (["metaphlan"] if "humann" in tools and "metaphlan" not in tools else [])
