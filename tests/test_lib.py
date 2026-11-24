"""Shared table, FASTA and state helpers used by new workflow scripts."""

import json
import os
import stat
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow/scripts"))
from lib.fasta import n50, read_fasta, sequence_lengths  # noqa: E402
from lib.states import COMPLETED, EMPTY_CANDIDATES, public_state, read_state, write_status  # noqa: E402
from lib.tables import read_tsv, write_tsv  # noqa: E402


def test_tsv_round_trip_writes_missing_as_na(tmp_path):
    path = tmp_path / "t.tsv"
    write_tsv(path, [{"a": 1, "b": None}], ["a", "b"])
    assert path.read_text() == "a\tb\n1\tNA\n"
    assert read_tsv(path, required=["a"]) == (["a", "b"], [{"a": "1", "b": "NA"}])


@pytest.mark.parametrize("mask, mode", [(0o022, 0o644), (0o002, 0o664), (0o077, 0o600)])
def test_tsv_gets_the_mode_of_an_ordinary_file(tmp_path, mask, mode):
    """Tables were written 0600 through mkstemp, so the project group could not read results."""
    old = os.umask(mask)
    try:
        write_tsv(tmp_path / "t.tsv", [{"a": 1}], ["a"])
    finally:
        os.umask(old)
    assert stat.S_IMODE((tmp_path / "t.tsv").stat().st_mode) == mode


@pytest.mark.parametrize("text", ["", "a\ta\n1\t2\n", "a\tb\n1\n"])
def test_tsv_rejects_malformed_tables(tmp_path, text):
    path = tmp_path / "t.tsv"
    path.write_text(text)
    with pytest.raises(ValueError):
        read_tsv(path)


def test_tsv_requires_columns(tmp_path):
    path = tmp_path / "t.tsv"
    path.write_text("a\n1\n")
    with pytest.raises(ValueError, match="missing required"):
        read_tsv(path, required=["b"])


def test_fasta_lengths_and_n50(tmp_path):
    path = tmp_path / "s.fna"
    path.write_text(">a desc\nAC\nGT\n>b\nA\n")
    assert list(read_fasta(path)) == [("a", "ACGT"), ("b", "A")]
    assert sequence_lengths(path) == {"a": 4, "b": 1}
    assert n50([10, 8, 5, 3, 2]) == 8
    assert n50([]) is None


@pytest.mark.parametrize("text", [">a\nA\n>a\nC\n", "ACGT\n", ">\nA\n"])
def test_fasta_rejects_invalid_records(tmp_path, text):
    path = tmp_path / "s.fna"
    path.write_text(text)
    with pytest.raises(ValueError):
        sequence_lengths(path)


def test_states_map_legacy_words_and_reject_unknown(tmp_path):
    assert public_state("succeeded") == COMPLETED
    assert public_state("no_candidates") == EMPTY_CANDIDATES
    with pytest.raises(ValueError):
        public_state("done")
    write_status(tmp_path / "status.json", COMPLETED, rows=2)
    assert json.loads((tmp_path / "status.json").read_text())["rows"] == 2
    assert read_state(tmp_path / "status.json") == COMPLETED
    with pytest.raises(ValueError):
        write_status(tmp_path / "status.json", "succeeded")
