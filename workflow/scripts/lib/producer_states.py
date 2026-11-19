"""State words of producers that keep their own word under ``status`` (docs/usage/status-schema.md).

Most producers write ``{"state": PUBLIC_STATE}`` through ``lib.states.write_status``. A few (crispr and
MetaPhlAn in ``extensions/operations.py``, the MAG steps in ``mag/operations.py``) keep a more specific
word of their own, because it says more than the public state (``no_spacers_detected``: no CRISPR array
or no spacer to search; ``no_matches``: spacers were searched and none met the rules). They write both:
``state`` (public, what ``status``, stage acceptance and the HTML report read) and ``status`` (the word).
Records of earlier runs have only the word; ``status`` translates it with ``PRODUCER_WORDS``.

This is the single table; ``control/status_schema.py`` documents it and a test checks that every word a
producer writes appears here.
"""

from __future__ import annotations

from lib.states import COMPLETED, EMPTY_CANDIDATES, FILTERED_ALL, NO_HITS, public_state

PRODUCER_WORDS = {
    "selected": COMPLETED,  # mag_quality: genomes passed the selection
    "no_qualifying_genomes": FILTERED_ALL,  # mag_quality: candidates were assessed, none passed
    "no_spacers_detected": NO_HITS,  # crispr: no array in the sample; in the shared step, no spacer to search
    "no_matches": NO_HITS,  # crispr: no spacer hit met the identity, coverage and difference rules
    "no_species_detected": NO_HITS,  # microbial_profiles: MetaPhlAn found only UNCLASSIFIED
    "no_bins": EMPTY_CANDIDATES,  # mag_binning: a binner formed no bin
    "no_proteins": EMPTY_CANDIDATES,  # mag_annotation: no protein was predicted, annotation not run
}


def producer_state(word: str) -> str:
    """Public state of a producer's own ``status`` word (or of a word already public or legacy);
    an unknown word is an error."""
    return public_state(PRODUCER_WORDS.get(word, word))


def producer_record(word: str, **details: object) -> dict:
    """The record body of a producer that keeps its own word: ``state`` (public) and ``status`` (the word)."""
    return {"schema_version": 1, "state": producer_state(word), "status": word, **details}
