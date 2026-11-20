"""Methods and tool choices recorded by the functional_annotation module."""

from control.methods import NOTHING_SELECTED, listing, proteins_of_catalog


def paragraph(p, n, run, source_run=None):
    parts = []
    if p["diamond_databases"]:
        parts.append(
            f"{n('diamond')} blastp (--sensitive, best hit per protein, E-value at most {p['evalue']:g}, identity "
            f"at least {p['min_identity']:g}%, query coverage at least {p['query_coverage']:g}% and subject "
            f"coverage at least {p['subject_coverage']:g}%) against {listing(list(p['diamond_databases']))}; "
            "hits with at least 60% identity and 70% query and subject coverage were also counted as strict"
        )
    if p["hmm_profiles"] and p["hmm_gathering_cutoff"]:
        parts.append(
            f"{n('hmmer')} hmmsearch with each profile's own gathering cutoff (--cut_ga) against "
            f"{listing(list(p['hmm_profiles']))}; a reported hit is a similarity hit that meets the profile "
            "database's family threshold"
        )
    elif p["hmm_profiles"]:
        parts.append(
            f"{n('hmmer')} hmmsearch with its default reporting thresholds (E-value at most 10 per sequence "
            f"and domain) against {listing(list(p['hmm_profiles']))}; no gathering or trusted cut-off was applied, "
            "so a reported hit is a similarity hit, not a family assignment"
        )
    if p["amrfinder"]:
        parts.append(f"{n('amrfinderplus')} (--plus)")
    texts = []
    if parts:
        texts.append(f"The {proteins_of_catalog(n, run)} were searched with " + "; ".join(parts) + ".")
    if p["resfinder"]:
        texts.append(
            f"The vOTU representative sequences were searched against ResFinder with {n('blast')} blastn "
            "(E-value at most 1e-5); every hit was kept, without ResFinder's own identity and coverage "
            "thresholds, so these are similarity hits, not ResFinder gene calls."
        )
    if not texts:
        return NOTHING_SELECTED
    return " ".join(texts) + " Hits are sequence similarity to reference genes, not evidence of expression."


def tools(p, run=None):
    genes = ["prodigal"] if run is None or run.predicts_proteins() else []
    return (
        genes
        + (["diamond"] if p.get("diamond_databases") else [])
        + (["hmmer"] if p.get("hmm_profiles") else [])
        + (["amrfinderplus"] if p.get("amrfinder") else [])
        + (["blast"] if p.get("resfinder") else [])
    )
