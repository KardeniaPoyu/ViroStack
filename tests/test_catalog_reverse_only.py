"""The pair ANI audit reports the coverage of the shorter sequence of each pair and marks pairs that pass
the thresholds only in the reverse direction (audit V33 part (a), goal audit-batch5 K5, decision B5-D3).

Part (b), whether such a pair joins a vOTU, is the owner's research decision and is not made here: the
ANI table aniclust reads, and so every cluster, must stay exactly what it was before this change. The
expected ANI rows and clusters below are literals taken from the code before the change.

The alignment rows are synthetic, built by `test_catalog_pair_ani.hsp` from BLAST trace-back strings;
clustering runs the vendored CheckV aniclust.
"""

import importlib
import sys
from pathlib import Path

import pytest

from test_catalog_pair_ani import finish, hsp, stub_path, tsv, write_rows  # noqa: F401

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow/scripts/catalogs"))

# The audit's case. L (2,000 bp) against S (1,000 bp): the record L -> S, the one aniclust takes an
# edge from (L is clustered first), covers 810 of S's 1,000 bases and fails the 85% coverage
# threshold; the record S -> L alone covers 900 of S's bases at 100% identity. Before this change the
# audit judged both records by target coverage (81.0 and 45.0) and called both false.
CASE = [
    hsp("L", "S", 1, 1, "810", 2000, 1000),
    hsp("S", "L", 1, 1, "900", 1000, 2000),
]
# Controls: P -> Q passes forward (Q covered 90%) and Q -> P too: no flag. M -> N passes forward,
# N -> M fails: no flag. Their reverse records still report the shorter sequence's coverage.
CONTROLS = [
    hsp("P", "Q", 1, 1, "900", 1500, 1000),
    hsp("Q", "P", 1, 1, "950", 1000, 1500),
    hsp("M", "N", 1, 1, "950", 1200, 1000),
    hsp("N", "M", 1, 1, "500", 1000, 1200),
]
# Equal length: A comes before B in the catalog FASTA, so aniclust visits A first and takes the edge
# from A -> B (fails, 80%); B -> A passes (90%) and is reverse-only.
TIE = [
    hsp("A", "B", 1, 1, "800", 1000, 1000),
    hsp("B", "A", 1, 1, "900", 1000, 1000),
]
LENGTHS = {"L": 2000, "S": 1000, "P": 1500, "Q": 1000, "M": 1200, "N": 1000, "A": 1000, "B": 1000}
ROWS = [*CASE, *CONTROLS, *TIE]

# The ANI table aniclust read before this change, byte for byte.
ANI_BEFORE = (
    "qname\ttname\tnum_alns\tpid\tqcov\ttcov\n"
    "L\tS\t1\t100.0\t40.5\t81.0\n"
    "S\tL\t1\t100.0\t90.0\t45.0\n"
    "P\tQ\t1\t100.0\t60.0\t90.0\n"
    "Q\tP\t1\t100.0\t95.0\t63.33\n"
    "M\tN\t1\t100.0\t79.17\t95.0\n"
    "N\tM\t1\t100.0\t50.0\t41.67\n"
    "A\tB\t1\t100.0\t80.0\t80.0\n"
    "B\tA\t1\t100.0\t90.0\t90.0\n"
)
# What aniclust made of it before this change (catalog FASTA in LENGTHS order).
CLUSTERS_BEFORE = "L\tL\nP\tP,Q\nM\tM,N\nS\tS\nA\tA\nB\tB\n"


@pytest.fixture
def pa():
    return importlib.import_module("pair_ani")


def audit_rows(pa, tmp_path, rows, rank=None):
    table = write_rows(tmp_path / "pairs.tsv", rows)
    summary = pa.compute(table, tmp_path / "ani.tsv", tmp_path / "audit.tsv", 95, 0, 85, rank=rank)
    return {(r["qname"], r["tname"]): r for r in tsv(tmp_path / "audit.tsv")}, summary


def test_audit_reports_the_shorter_sequence_and_marks_the_reverse_only_pair(pa, tmp_path):
    audit, summary = audit_rows(pa, tmp_path, ROWS, rank={name: i for i, name in enumerate(LENGTHS)})
    view = {
        key: (r["shorter_sequence_coverage"], r["meets_thresholds"], r["passes_only_in_reverse"])
        for key, r in audit.items()
    }
    assert view == {
        # meets_thresholds stays the edge test aniclust applies to the row (min_tcov on the target)
        ("L", "S"): ("81.0", "false", "false"),
        ("S", "L"): ("90.0", "false", "true"),
        ("P", "Q"): ("90.0", "true", "false"),
        ("Q", "P"): ("95.0", "false", "false"),
        ("M", "N"): ("95.0", "true", "false"),
        ("N", "M"): ("50.0", "false", "false"),
        ("A", "B"): ("80.0", "false", "false"),
        # the row passes the edge test, but aniclust has already made A a centroid when it reaches B
        ("B", "A"): ("90.0", "true", "true"),
    }
    assert summary["pairs_passing_only_in_reverse"] == 2
    assert pa.AUDIT_FIELDS[-2:] == ["shorter_sequence_coverage", "passes_only_in_reverse"]
    assert (tmp_path / "audit.tsv").read_text().splitlines()[0].split("\t") == pa.AUDIT_FIELDS
    # Nothing aniclust reads changes.
    assert (tmp_path / "ani.tsv").read_text() == ANI_BEFORE
    assert not list(tmp_path.glob("audit.tsv.*")), "the second pass leaves no partial file behind"


def test_without_the_catalog_order_an_equal_length_pair_is_judged_by_its_target(pa, tmp_path):
    # pair_ani on its own (no catalog FASTA) cannot tell which of two equal-length sequences aniclust
    # visits first: the target counts as the shorter one, as aniclust reads it, and no tie is flagged.
    audit, summary = audit_rows(pa, tmp_path, ROWS)
    assert audit[("B", "A")]["shorter_sequence_coverage"] == "90.0"
    assert audit[("B", "A")]["passes_only_in_reverse"] == "false"
    assert audit[("S", "L")]["passes_only_in_reverse"] == "true"
    assert summary["pairs_passing_only_in_reverse"] == 1


def test_a_reverse_record_without_a_forward_record_is_reverse_only(pa, tmp_path):
    # BLAST may report only one direction of a pair.
    audit, summary = audit_rows(pa, tmp_path, [CASE[1]])
    assert audit[("S", "L")]["passes_only_in_reverse"] == "true"
    assert summary["pairs_passing_only_in_reverse"] == 1


def test_an_unknown_sequence_in_the_catalog_order_is_an_error(pa, tmp_path):
    with pytest.raises(ValueError, match="not in the catalog"):
        audit_rows(pa, tmp_path, TIE, rank={"A": 0})


def test_catalog_clusters_are_unchanged_and_the_audit_marks_the_pair(tmp_path, stub_path):
    # BLAST writes the rows of one query together: its self-hit, then its other targets.
    shard = []
    for name, n in LENGTHS.items():
        shard += [hsp(name, name, 1, 1, str(n), n, n), *(r for r in ROWS if r["qaccver"] == name)]
    groups, status = finish(tmp_path, "unique_columns", LENGTHS, shard, "k5")
    out = tmp_path / "k5_results"
    # Cluster membership byte-identical to the code before this change: the reverse-only pairs S -> L
    # and B -> A do not join a vOTU (part (b) is open).
    assert (out / "clusters.tsv").read_text() == CLUSTERS_BEFORE
    assert groups == {"L": {"L"}, "P": {"P", "Q"}, "M": {"M", "N"}, "S": {"S"}, "A": {"A"}, "B": {"B"}}
    assert (Path(status["native_work"]) / "ani.tsv").read_text() == ANI_BEFORE
    audit = {(r["qname"], r["tname"]): r for r in tsv(out / "pair_ani_audit.tsv")}
    flagged = sorted(key for key, r in audit.items() if r["passes_only_in_reverse"] == "true")
    assert flagged == [("B", "A"), ("S", "L")]
    assert status["pair_ani"]["pairs_passing_only_in_reverse"] == 2
    assert status["pair_ani"]["order_sensitive_clustering"]["changes_clustering"] is False
