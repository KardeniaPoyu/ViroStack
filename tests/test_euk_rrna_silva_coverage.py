"""SILVA LCA: query coverage from query coordinates and ties cut by blastn's target cap (audit V19).

Hit rows are written by hand in the rule's ``-outfmt 6`` order
(qseqid stitle pident length qlen slen evalue bitscore qstart qend); not run with BLAST+.
"""

import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow/scripts"))
from euk_rrna import silva  # noqa: E402

CAP = 10
EUK = "Eukaryota;Amoebozoa;Discosea;Acanthamoeba;"
TAXONOMY = {f"t{index}": EUK + f"Acanthamoeba sp{index};" for index in range(12)}
TAXONOMY["fungus"] = "Eukaryota;Fungi;Ascomycota;Aspergillus;"


def hits_file(tmp_path, rows):
    path = tmp_path / "hits.tsv"
    path.write_text("".join("\t".join(map(str, row)) + "\n" for row in rows))
    return path


def row(query, subject, length, qstart, qend, bitscore, qlen=1000):
    return [query, subject, 99.0, length, qlen, 1800, "1e-50", bitscore, qstart, qend]


def classify(tmp_path, queries, rows):
    hits = silva.read_hits(hits_file(tmp_path, rows))
    found = silva.classify(queries, hits, TAXONOMY, 0.98, 0.5, CAP)
    return {r["query_id"]: r for r in found}


def test_a_gapped_alignment_counts_only_the_query_bases_it_spans(tmp_path):
    rows = [
        # 520 alignment columns, 40 of them gaps in the query: the query span is 480 of 1000 bases,
        # below the 0.5 coverage; the alignment length alone passed it before.
        row("a|gapped", "t1", 520, 1, 480, 900.0),
        # A reverse-written interval spans the same bases as a forward one.
        row("a|covering", "t2", 600, 600, 1, 1000.0),
    ]
    found = classify(tmp_path, {"a|gapped": 1000, "a|covering": 1000}, rows)
    assert (found["a|gapped"]["state"], found["a|gapped"]["n_hits_used"]) == ("no_hit", 0)
    assert found["a|covering"]["state"] == "assigned" and found["a|covering"]["n_hits_used"] == 1


def test_query_coordinates_beyond_the_query_are_refused(tmp_path):
    with pytest.raises(ValueError, match="beyond the query length"):
        silva.read_hits(hits_file(tmp_path, [row("a|q", "t1", 600, 1, 1200, 900.0)]))


def test_ties_at_the_target_cap_are_reported(tmp_path):
    queries = {"a|tied_at_cap": 1000, "a|weak_tail": 1000, "a|below_cap": 1000}
    rows = [row("a|tied_at_cap", f"t{index}", 1000, 1, 1000, 1500.0) for index in range(CAP)]
    # The weakest of ten returned targets is under 0.98 x best: unseen targets are weaker still.
    rows += [row("a|weak_tail", f"t{index}", 1000, 1, 1000, 1500.0) for index in range(CAP - 1)]
    rows += [row("a|weak_tail", "fungus", 1000, 1, 1000, 1000.0)]
    rows += [row("a|below_cap", f"t{index}", 1000, 1, 1000, 1500.0) for index in range(CAP - 1)]
    found = classify(tmp_path, queries, rows)
    tied = found["a|tied_at_cap"]
    assert (tied["targets_returned"], tied["target_cap_reached"], tied["lca_may_be_truncated"]) == (
        10,
        "true",
        "true",
    )
    assert tied["lca"] == "Eukaryota;Amoebozoa;Discosea;Acanthamoeba" and tied["n_hits_used"] == 10
    weak = found["a|weak_tail"]
    assert (weak["target_cap_reached"], weak["lca_may_be_truncated"], weak["n_hits_used"]) == (
        "true",
        "false",
        9,
    )
    below = found["a|below_cap"]
    assert (below["targets_returned"], below["target_cap_reached"], below["lca_may_be_truncated"]) == (
        9,
        "false",
        "false",
    )


def test_several_hsps_of_one_target_count_it_once(tmp_path):
    rows = [row("a|q", "t1", 1000, 1, 1000, 1500.0), row("a|q", "t1", 300, 1, 300, 400.0)]
    found = classify(tmp_path, {"a|q": 1000}, rows)
    assert found["a|q"]["targets_returned"] == 1 and found["a|q"]["target_cap_reached"] == "false"


def test_no_hit_states_say_whether_the_cap_could_hide_a_counting_hit(tmp_path):
    queries = {"a|nothing": 1000, "a|short_hits_at_cap": 1000}
    rows = [row("a|short_hits_at_cap", f"t{index}", 300, 1, 300, 500.0) for index in range(CAP)]
    found = classify(tmp_path, queries, rows)
    nothing = found["a|nothing"]
    assert (nothing["state"], nothing["targets_returned"], nothing["lca_may_be_truncated"]) == (
        "no_hit",
        0,
        "false",
    )
    short = found["a|short_hits_at_cap"]
    assert (short["state"], short["target_cap_reached"], short["lca_may_be_truncated"]) == (
        "no_hit",
        "true",
        "true",
    )


def test_rule_passes_one_cap_to_blast_and_to_the_lca_step():
    rules = (ROOT / "modules/euk_rrna/rules.smk").read_text()
    assert "EUK_SILVA_MAX_TARGETS = 10" in rules
    assert "-max_target_seqs {params.max_targets}" in rules
    assert "--max-target-seqs {params.max_targets}" in rules
    assert '"6 qseqid stitle pident length qlen slen evalue bitscore qstart qend"' in rules
    assert silva.HIT_FIELDS == "qseqid stitle pident length qlen slen evalue bitscore qstart qend".split()
