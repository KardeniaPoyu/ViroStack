"""Audit of MAG/host table builders: a table that cannot be ranked is refused, not read first-row-wins."""

import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "workflow/scripts/host"))
from collect_iphop_tool_evidence import read_rafah, read_wish  # noqa: E402


def test_wish_without_rank_column_is_refused(tmp_path):
    # Without WiSHrank every row used to get the placeholder rank 999999, so the first row won
    # and "999999" was written out as if it were the tool's rank.
    table = tmp_path / "wishparsed.csv"
    table.write_text("Virus,Host,Ll,P-value\nv1,worse,-9,0.1\nv1,better,-3,0.01\n")
    with pytest.raises(ValueError, match="WiSHrank"):
        read_wish(table)


def test_rafah_without_rank_column_is_refused(tmp_path):
    table = tmp_path / "rafahparsed.csv"
    table.write_text("Virus,Host_genus,RaFAH_score,Translated_genus\nv1,low,0.1,L\nv1,high,0.9,H\n")
    with pytest.raises(ValueError, match="RaFAH_rank"):
        read_rafah(table)


def test_best_rank_wins_whatever_the_row_order(tmp_path):
    wish = tmp_path / "wishparsed.csv"
    wish.write_text(
        "Virus,Host,Ll,P-value,WiSHrank\nv1,second,-9,0.1,2\nv1,first,-3,0.01,1\nv1,third,-12,0.5,3\n"
    )
    rafah = tmp_path / "rafahparsed.csv"
    rafah.write_text(
        "Virus,Host_genus,RaFAH_score,RaFAH_rank,Translated_genus\nv1,first,0.9,1,F\nv1,second,0.2,2,S\n"
    )
    assert read_wish(wish)["v1"]["wish_host"] == "first"
    assert read_rafah(rafah)["v1"]["rafah_host_genus"] == "first"
