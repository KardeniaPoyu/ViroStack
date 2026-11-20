"""Legacy taxonomy reconciliation of saved annotation fields."""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
from modules.viral_annotation.scripts.native_tables import RANKS, imgvr_passes, parse_imgvr_taxonomy  # noqa: E402


def names_taxon(value):
    """A rank value that names a taxon: not empty, ``Unclassified`` or a ``X_Unclassified`` filler."""
    value = (value or "").strip()
    return bool(value) and value != "Unclassified" and not value.endswith("_Unclassified")


# phabox_family_check: whether PhaBOX's family fills in a geNomad call without a family (B4-D10).
FAMILY_TAKEN = "taken"


def phabox_family_check(rec):
    """Whether PhaBOX's family may fill in geNomad's missing family (decision B4-D10).

    "" when the question does not arise: geNomad names a family, or PhaBOX names none. Otherwise
    ``taken`` when PhaBOX's own lineage names geNomad's class and, where both name an order, the same
    order; ``class_conflict`` when PhaBOX names another class; ``phabox_no_class`` when PhaBOX's
    lineage names no class and ``genomad_no_class`` when geNomad's names none (no class to check
    the two against, so the family is not taken); ``order_conflict`` when the classes agree and the
    orders differ (not taken: the decision does not settle it). Names are compared as written.
    """
    if names_taxon(rec.get("genomad_family")) or not names_taxon(rec.get("phabox_family")):
        return ""
    if not names_taxon(rec.get("genomad_class")):
        return "genomad_no_class"
    if not names_taxon(rec.get("phabox_class")):
        return "phabox_no_class"
    if rec["phabox_class"].strip() != rec["genomad_class"].strip():
        return "class_conflict"
    orders = [rec.get(f"{tool}_order") for tool in ("genomad", "phabox")]
    if all(names_taxon(order) for order in orders) and orders[0].strip() != orders[1].strip():
        return "order_conflict"
    return FAMILY_TAKEN


def genomad_taxonomy(rec):
    """geNomad's taxonomy, its missing family filled in from PhaBOX when ``phabox_family_check`` allows.

    Only the family is taken (its genus becomes ``FAMILY_Unclassified`` when geNomad names none);
    every other rank, PhaBOX's order and genus included, stays geNomad's.
    """
    taxonomy = {rank: rec.get(f"genomad_{rank}", "Unclassified") for rank in RANKS}
    if phabox_family_check(rec) == FAMILY_TAKEN:
        family = rec["phabox_family"].strip()
        taxonomy["family"] = family
        if not names_taxon(taxonomy["genus"]):
            taxonomy["genus"] = f"{family}_Unclassified"
    return taxonomy


def choose_consensus(rec, identity_percent=95.0, query_coverage_percent=85.0, *, phabox_fallback=False):
    """One taxonomy per vOTU: IMG/VR above both thresholds, else geNomad, else PhaBOX2.

    The order is a priority, not a comparison of depth: geNomad wins whenever it names a class (audit
    V13, values unchanged). Since decision B4-D10 a geNomad call without a family takes PhaBOX's family
    when PhaBOX's lineage names the same class (``genomad_taxonomy``); ``consensus_family_evidence``
    names the family's source. Before, geNomad's ``CLASS_Unclassified`` family stood.
    """
    try:
        strict_imgvr = imgvr_passes(
            float(rec.get("imgvr_pident") or 0),
            float(rec.get("imgvr_qcov") or 0),
            identity_percent,
            query_coverage_percent,
        )
    except ValueError:
        strict_imgvr = False
    if strict_imgvr and rec.get("imgvr_lineage"):
        return "IMGVR_strict", "high", parse_imgvr_taxonomy(rec["imgvr_lineage"])
    if (
        phabox_fallback
        and not names_taxon(rec.get("genomad_class"))
        and names_taxon(rec.get("phabox_family"))
    ):
        return "PhaBOX2", "medium", {rank: rec.get(f"phabox_{rank}", "Unclassified") for rank in RANKS}
    if rec.get("genomad_class", "Unclassified") != "Unclassified":
        return "geNomAD", "medium", genomad_taxonomy(rec)
    if rec.get("phabox_family", "Unclassified") != "Unclassified":
        return "PhaBOX2", "medium", {rank: rec.get(f"phabox_{rank}", "Unclassified") for rank in RANKS}
    return "unclassified", "low", {rank: "Unclassified" for rank in RANKS}


def consensus_family_evidence(rec, chosen, taxonomy):
    """``consensus_family_source`` and ``phabox_family_check`` of a chosen taxonomy (decision B4-D10).

    The source is the tool whose family the consensus names (``IMGVR_strict``, ``geNomAD``,
    ``PhaBOX2``), ``PhaBOX2`` also when it filled in a geNomad call, or ``none`` when the consensus
    names no family. The check is reported for geNomad calls only.
    """
    check = phabox_family_check(rec) if chosen == "geNomAD" else ""
    if not names_taxon(taxonomy.get("family")):
        source = "none"
    elif check == FAMILY_TAKEN:
        source = "PhaBOX2"
    else:
        source = chosen
    return {"consensus_family_source": source, "phabox_family_check": check}


def finest_rank(taxonomy):
    """The lowest rank a taxonomy names (``Unclassified`` and ``X_Unclassified`` name nothing), or ""."""
    named = [
        rank
        for rank in RANKS
        if (taxonomy.get(rank) or "Unclassified") != "Unclassified"
        and not str(taxonomy.get(rank)).endswith("_Unclassified")
    ]
    return named[-1] if named else ""


def consensus_rank_evidence(rec, chosen, identity_percent=95.0, query_coverage_percent=85.0):
    """The rank the chosen taxonomy reaches, and the other usable sources that reach a lower rank.

    A source is usable when the priority could pick it: IMG/VR above both thresholds with a lineage,
    geNomad with a class, PhaBOX with a family; each is listed by its own taxonomy. The rank reached by
    a geNomad choice counts a family filled in from PhaBOX (``genomad_taxonomy``, decision B4-D10).
    Example: geNomad ``Caudoviricetes`` with an unclassified family and a PhaBOX family of another
    class; ``consensus_rank`` is then ``class`` and ``consensus_finer_rank_sources`` ``PhaBOX2:family``.
    Nothing here changes the chosen taxonomy.
    """
    candidates = {}
    try:
        strict = imgvr_passes(
            float(rec.get("imgvr_pident") or 0),
            float(rec.get("imgvr_qcov") or 0),
            identity_percent,
            query_coverage_percent,
        )
    except ValueError:
        strict = False
    if strict and rec.get("imgvr_lineage"):
        candidates["IMGVR_strict"] = parse_imgvr_taxonomy(rec["imgvr_lineage"])
    if rec.get("genomad_class", "Unclassified") != "Unclassified":
        candidates["geNomAD"] = {rank: rec.get(f"genomad_{rank}", "Unclassified") for rank in RANKS}
    if rec.get("phabox_family", "Unclassified") != "Unclassified":
        candidates["PhaBOX2"] = {rank: rec.get(f"phabox_{rank}", "Unclassified") for rank in RANKS}
    reached = finest_rank(genomad_taxonomy(rec) if chosen == "geNomAD" else candidates.get(chosen, {}))
    depth = RANKS.index(reached) if reached else -1
    finer = [
        f"{source}:{finest_rank(taxonomy)}"
        for source, taxonomy in candidates.items()
        if source != chosen and finest_rank(taxonomy) and RANKS.index(finest_rank(taxonomy)) > depth
    ]
    return {"consensus_rank": reached, "consensus_finer_rank_sources": ";".join(finer)}
