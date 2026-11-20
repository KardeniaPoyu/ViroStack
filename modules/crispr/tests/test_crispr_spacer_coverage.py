"""CRISPR spacer matches: spacer coverage from query coordinates, gaps counted as differences (audit V18).

The thresholds are those of the original protocol (identity >= 95%, at most one spacer base outside the
alignment, at most one difference); only how coverage and differences are measured is tested here.
Rows are blastn-short ``-outfmt 6`` in the column order the rule asks for:
qseqid sseqid pident length mismatch gapopen qlen qstart qend sstart send evalue bitscore.
"""

import csv
import importlib.util
import json
from pathlib import Path
from types import SimpleNamespace

import pytest

ROOT = Path(__file__).resolve().parents[3]
spec = importlib.util.spec_from_file_location(
    "ext_ops_v18", ROOT / "workflow/scripts/extensions/operations.py"
)
ext = importlib.util.module_from_spec(spec)
spec.loader.exec_module(ext)


def row(name, pident, length, mismatch, gapopen, qlen, qstart, qend, sstart, send):
    return [name, "votu1", pident, length, mismatch, gapopen, qlen, qstart, qend, sstart, send, "1e-9", "60"]


def run_filter(tmp_path, rows, expected):
    """Filter rows; the number kept must be ``expected``; returns the kept rows of hits.tsv by spacer."""
    source, output = tmp_path / "raw.tsv", tmp_path / "hits.tsv"
    source.write_text("".join("\t".join(map(str, r)) + "\n" for r in rows))
    assert ext.filter_spacer_hits(source, output) == expected
    with output.open(newline="") as handle:
        kept = list(csv.DictReader(handle, delimiter="\t"))
    assert len(kept) == expected
    return {r["qseqid"]: r for r in kept}


def test_missing_spacer_end_hidden_by_a_gap_is_not_a_match(tmp_path):
    # 40 bp spacer, bases 39-40 outside the HSP; one gap in the spacer (target has an extra base)
    # makes the HSP 39 columns long, so the old "length >= spacer length - 1" passed it.
    assert run_filter(tmp_path, [row("missing_end", 97.44, 39, 0, 1, 40, 1, 38, 100, 138)], 0) == {}


def test_one_missing_end_base_is_still_allowed(tmp_path):
    kept = run_filter(tmp_path, [row("one_short", 97.44, 39, 1, 0, 40, 1, 39, 200, 162)], 1)
    assert set(kept) == {"one_short"}
    assert kept["one_short"]["spacer_aligned_bases"] == "39"
    assert kept["one_short"]["spacer_unaligned_bases"] == "1"
    assert kept["one_short"]["gap_columns"] == "0" and kept["one_short"]["differences"] == "1"


def test_a_gap_counts_as_a_difference(tmp_path):
    rows = [
        # Full spacer, one gap in the target, no mismatch: one difference, kept.
        row("gap_only", 97.5, 40, 0, 1, 40, 1, 40, 1, 39),
        # Full spacer, one gap in the target and one mismatch: two differences, refused
        # (the old filter read only the mismatch column and kept it).
        row("gap_and_mismatch", 95.0, 40, 1, 1, 40, 1, 40, 1, 39),
    ]
    kept = run_filter(tmp_path, rows, 1)
    assert set(kept) == {"gap_only"}
    assert kept["gap_only"]["gap_columns"] == "1" and kept["gap_only"]["differences"] == "1"


def test_mismatches_alone_follow_the_unchanged_limit(tmp_path):
    rows = [
        row("one_mismatch", 97.5, 40, 1, 0, 40, 1, 40, 1, 40),
        row("two_mismatches", 95.0, 40, 2, 0, 40, 1, 40, 1, 40),
        row("low_identity", 94.9, 40, 0, 0, 40, 1, 40, 1, 40),
    ]
    assert set(run_filter(tmp_path, rows, 1)) == {"one_mismatch"}


def test_coordinates_that_disagree_with_the_length_are_refused(tmp_path):
    source = tmp_path / "raw.tsv"
    source.write_text("\t".join(map(str, row("bad", 99, 20, 0, 0, 40, 1, 30, 1, 30))) + "\n")
    with pytest.raises(ValueError, match="disagree"):
        ext.filter_spacer_hits(source, tmp_path / "hits.tsv")


def test_no_spacer_table_keeps_the_header_and_status_names_the_criteria(tmp_path, monkeypatch):
    empty = tmp_path / "empty.fa"
    empty.write_text("")
    ext.spacer_match(SimpleNamespace(out=str(tmp_path / "none"), inputs=[str(empty)]))
    header = (tmp_path / "none/hits.tsv").read_text().split("\n")[0].split("\t")
    assert header[-4:] == ["spacer_aligned_bases", "spacer_unaligned_bases", "gap_columns", "differences"]

    spacers = tmp_path / "spacers.fna"
    spacers.write_text(">s1|a\nACGT\n")
    blast_rows = [row("s1|a", 100, 40, 0, 0, 40, 1, 40, 1, 40)]

    def fake_run(argv, **kwargs):
        if argv[0] == "blastn":
            kwargs["stdout"].write("".join("\t".join(map(str, r)) + "\n" for r in blast_rows))

    monkeypatch.setattr(ext, "run", fake_run)
    catalog = tmp_path / "catalog.fna"
    catalog.write_text(">r1\nACGT\n")
    args = SimpleNamespace(
        out=str(tmp_path / "match"),
        inputs=[str(spacers)],
        catalog=str(catalog),
        threads=1,
        min_identity=95.0,
        max_mismatch=1,
    )
    ext.spacer_match(args)
    status = json.loads((tmp_path / "match/status.json").read_text())
    assert status["status"] == "completed" and status["hits"] == 1
    assert status["criteria"]["difference"] == "mismatch or gap column"
    assert status["criteria"]["max_spacer_unaligned_bases"] == 1
