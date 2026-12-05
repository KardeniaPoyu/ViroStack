"""geNomad lineages are read by position; one that left out empty ranks is refused, not misplaced."""

import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "workflow/scripts"))
from tables import source_functions as source  # noqa: E402

REAL = "Viruses;Duplodnaviria;Heunggongvirae;Uroviricota;Caudoviricetes;;Zobellviridae"


def test_real_geNomad_lineage_keeps_empty_ranks_in_place():
    parsed = source.parse_genomad_lineage(REAL)
    assert parsed["class"] == "Caudoviricetes"
    assert parsed["order"] == "Caudoviricetes_Unclassified"
    assert parsed["family"] == "Zobellviridae"


def test_empty_lineage_is_unclassified():
    assert set(source.parse_genomad_lineage("").values()) == {"Unclassified"}


def test_lineage_that_stops_early_is_read_from_the_top():
    assert source.parse_genomad_lineage("Viruses;Duplodnaviria")["realm"] == "Duplodnaviria"
    assert source.parse_genomad_lineage("Viruses")["realm"] == "Unclassified"


def test_lineage_without_its_empty_rank_is_refused():
    shortened = "Viruses;Duplodnaviria;Heunggongvirae;Uroviricota;Caudoviricetes;Zobellviridae"
    with pytest.raises(ValueError, match="ending marks a family"):
        source.parse_genomad_lineage(shortened)


def test_lineage_with_too_many_ranks_is_refused():
    with pytest.raises(ValueError, match="more ranks"):
        source.parse_genomad_lineage("Viruses;a;b;c;d;e;f;g;h")
