"""Render the established taxonomy columns from selected observations."""

from lib.states import DISABLED
from modules.taxonomy_consensus.scripts import consensus


def derive(read, row):
    if not any(read.states[tool] != DISABLED for tool in ("genomad", "phabox", "imgvr")):
        return {}
    provenance, confidence, taxonomy = consensus.choose_consensus(
        row, read.identity, read.coverage, phabox_fallback=read.phabox_fallback
    )
    selected = {
        "consensus_source": provenance,
        "consensus_confidence": confidence,
        **{f"consensus_{rank}": value for rank, value in taxonomy.items()},
    }
    combined = {**row, **selected}
    evidence = consensus.consensus_rank_evidence(combined, provenance, read.identity, read.coverage)
    family = consensus.consensus_family_evidence({**combined, **evidence}, provenance, taxonomy)
    return {**selected, **evidence, **family}
