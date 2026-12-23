"""Shares are of the whole sample: nothing unclassified or minor may vanish from the denominator."""

import importlib.util
from pathlib import Path

import pandas as pd
import pytest

SPEC = importlib.util.spec_from_file_location("composition_run", Path(__file__).parents[1] / "run.py")
composition = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(composition)

ABUNDANCE = pd.DataFrame({"S1": [50.0, 30, 10, 10], "S2": [0.0, 5, 5, 10]}, index=["a", "b", "c", "d"])
TAXONOMY = pd.DataFrame({"phylum": ["P1", "P2", "P3", "NA"]}, index=["d_", "b", "c", "d"])


def test_shares_by_hand():
    taxonomy = TAXONOMY.rename(index={"d_": "a"})
    table = composition.compose(ABUNDANCE, taxonomy, "phylum", top=1)
    # S1: P1 50, P2 30, P3 10, none 10 of 100. S2: 0, 25, 25, 50. Means: P1 25, P2 27.5, so P2 is first.
    assert list(table.index) == ["P2", "Other", "Unclassified"]
    assert list(table["S1"]) == [30, 60, 10] and list(table["S2"]) == [25, 25, 50]


def test_a_feature_without_a_taxonomy_row_is_an_error():
    with pytest.raises(composition.c.TableError, match="1 features, first 'a'"):
        composition.compose(ABUNDANCE, TAXONOMY, "phylum", top=2)
