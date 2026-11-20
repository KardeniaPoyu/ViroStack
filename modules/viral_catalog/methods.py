"""Method reporting owned by the viral_catalog module."""

from pathlib import Path
import json


def paragraph(p, n, run, source_run=None):
    clustered = (
        f"Sequences were clustered into vOTUs at {p['ani_percent']}% average nucleotide identity over at least "
        f"{p['shorter_sequence_coverage_percent']}% of the shorter sequence"
    )
    if p["ani_method"] == "checkv_anicalc":
        return (
            f"{clustered}, from an all-versus-all {n('blast')} megablast search and the anicalc and aniclust "
            "scripts of CheckV: per sequence pair, identity was the mean percent identity of the HSPs with an "
            "E-value of at most 1e-3, weighted by HSP length, and coverage the union of their intervals; the "
            "aniclust centroid represents each vOTU."
        )
    return (
        f"{clustered}. Identity and coverage came from an all-versus-all {n('blast')} megablast search: per "
        "sequence pair, the HSPs with an E-value of at most 1e-3 were taken by bitscore (then alignment length "
        "and start coordinates) and expanded into alignment columns from their BLAST btop strings, and a column "
        "was counted only if neither its query nor its target base had been counted before, so every base "
        "counted at most once. A gap column, which holds a base of one sequence only, was judged by that "
        "base alone, also inside an HSP whose other columns had been counted before. Identity was the share "
        "of identical columns among the counted columns, gap columns included (BLAST's percent identity "
        "convention), and coverage the share of each sequence's bases in them (ViroStack pair_ani). Sequences "
        "were then clustered from the longest with the aniclust script of CheckV; the cluster centroid "
        "represents each vOTU. As in aniclust, a sequence joined a centroid only through the search with the "
        "centroid as query; pairs that met the thresholds only with the shorter sequence as query are flagged "
        "in pair_ani_audit.tsv (passes_only_in_reverse) and were not used for clustering. A pair was order-sensitive when another valid order of its HSPs (every order "
        "of up to five overlapping HSPs, three fixed orders beyond that) would move it across a clustering "
        "threshold; such pairs are listed in pair_ani_audit.tsv, and aniclust was run a second time with the "
        "outcome of every order-sensitive pair reversed to test whether they change the vOTUs."
    )


def tools(p, run=None):
    return ["blast", "checkv"]


def result_sentence(run: Path) -> str:
    """This run's order-sensitive pairs and whether they change the vOTUs, from the catalog's status.json
    (decision B4-D3); empty when the catalog has not been built or used checkv_anicalc."""
    path = run / "results/viral_catalog/status.json"
    pair = json.loads(path.read_text()).get("pair_ani") if path.is_file() else None
    if not pair:
        return ""

    def counted(number, noun):
        return f"{number} {noun}" + ("" if number == 1 else "s")

    count, partial = pair["order_sensitive_pairs"], pair["order_search"].get("fixed_alternatives", 0)
    limited = (
        f" ({counted(partial, 'pair')} with more than five overlapping HSPs checked with three orders only)"
        if partial
        else ""
    )
    return order_sentence(pair, count, limited, counted) + reverse_only_sentence(pair, counted)


def order_sentence(pair: dict, count: int, limited: str, counted) -> str:
    if not count:
        return f" In this run, no order-sensitive pair was found among {counted(pair['pairs'], 'sequence pair')}{limited}."
    text = (
        f" In this run, {count} of {counted(pair['pairs'], 'sequence pair')} "
        f"{'was' if count == 1 else 'were'} order-sensitive{limited}"
    )
    check = pair.get("order_sensitive_clustering")
    if check is None:
        return text + "; whether they change the vOTUs was not tested for this catalog."
    if not check["changes_clustering"]:
        return text + "; reversing their outcomes left every vOTU unchanged."
    return text + (
        f"; reversing their outcomes changed {check['clusters_differing']} of {counted(check['votus'], 'vOTU')} "
        f"({counted(check['sequences_moved'], 'sequence')} assigned to another representative)."
    )


def reverse_only_sentence(pair: dict, counted) -> str:
    """Pairs that met the thresholds only with the shorter sequence as query (audit V33, decision B5-D3:
    not used for clustering); empty for a catalog built before the audit column existed."""
    reverse = pair.get("pairs_passing_only_in_reverse")
    if reverse is None:
        return ""
    if not reverse:
        return " No sequence pair met the thresholds only with the shorter sequence as query."
    return (
        f" {counted(reverse, 'sequence pair')} met the thresholds only with the shorter sequence as query "
        "and did not join a vOTU through that search."
    )
