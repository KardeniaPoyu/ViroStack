"""IMG/VR: designated best target and any qualifying target; overlapping HSPs; priority ranks (audit V13).

* The designated best target is the subject of the highest single HSP (today's rule, unchanged). A
  vOTU whose best target misses the thresholds can still have another target that meets them; the
  summary now says both (``imgvr_best_target_qualifies``, ``imgvr_any_target_qualifies``).
* Identity was the length-weighted mean of all HSPs of the pair, so two HSPs on the same query bases
  counted those bases twice. Each query base now counts once (HSPs in a fixed order; the hit table has
  no ``btop``, so an HSP's identity is spread over the query bases it adds).
* The priority (IMG/VR above both thresholds, else geNomad with a class, else PhaBOX with a family) is
  unchanged: geNomad's ``CLASS_Unclassified`` family still wins over a PhaBOX family. The annotation now
  shows it (``consensus_rank``, ``consensus_finer_rank_sources``).
"""

import csv
import subprocess
import sys
from pathlib import Path

from retained_summary_test_support import retained_input_args

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow/scripts"))
from tables import source_functions as source  # noqa: E402

SUMMARY = ROOT / "modules/result_summary/scripts/retained_build.py"


def hsp(
    subject,
    pident,
    qstart,
    qend,
    sstart,
    send,
    bitscore,
    qlen=1000,
    slen=2000,
    query="v1",
):
    length = abs(qend - qstart) + 1
    fields = [
        query,
        subject,
        pident,
        length,
        0,
        0,
        qstart,
        qend,
        sstart,
        send,
        "1e-50",
        bitscore,
        qlen,
        slen,
    ]
    return "\t".join(map(str, fields))


def hits(tmp_path, lines, **thresholds):
    path = tmp_path / "hits.tsv"
    path.write_text("\n".join(lines) + "\n")
    return source.best_imgvr_hits(path, **thresholds)["v1"]


def test_an_exact_duplicate_hsp_changes_nothing(tmp_path):
    # Guard: a repeated line (for example two hit files concatenated) already gave the same numbers.
    line = hsp("UVIG_A|x", 97.0, 1, 900, 1, 900, 1500)
    hit = hits(tmp_path, [line, line])
    assert (hit["imgvr_pident"], hit["imgvr_qcov"]) == (97.0, 0.9)


def test_hsps_on_the_same_query_bases_do_not_weight_identity_twice(tmp_path):
    # Two HSPs of one pair on query 1..900: a 97% one and a weaker 80% one onto another subject region.
    lines = [
        hsp("UVIG_A|x", 97.0, 1, 900, 1, 900, 1500),
        hsp("UVIG_A|x", 80.0, 1, 900, 1001, 1900, 900),
    ]
    hit = hits(tmp_path, lines)
    # Before: (97 * 900 + 80 * 900) / 1800 = 88.5, below 95, so IMG/VR could not set the taxonomy.
    assert hit["imgvr_pident"] == 97.0
    assert (hit["imgvr_qcov"], hit["imgvr_scov"]) == (0.9, 1800 / 2000)
    assert hit["imgvr_best_target_qualifies"] == "true"


def test_a_partial_overlap_counts_only_the_new_query_bases(tmp_path):
    lines = [
        hsp("UVIG_A|x", 98.0, 1, 500, 1, 500, 900),
        hsp("UVIG_A|x", 96.0, 451, 900, 501, 950, 800),
    ]
    hit = hits(tmp_path, lines)
    assert hit["imgvr_qcov"] == 0.9
    # The second HSP adds query 501..900 (400 bases), not its 450.
    assert round(hit["imgvr_pident"], 6) == round((98 * 500 + 96 * 400) / 900, 6)


def test_first_ranked_target_fails_while_another_qualifies(tmp_path):
    lines = [
        hsp("UVIG_A|x", 99.0, 1, 500, 1, 500, 1000),  # highest single HSP, query coverage 0.5
        hsp("UVIG_B|y", 97.0, 1, 450, 1, 450, 800),
        hsp("UVIG_B|y", 96.0, 451, 950, 451, 950, 790),  # B: coverage 0.95, identity about 96.5
    ]
    hit = hits(tmp_path, lines)
    assert (hit["imgvr_uvig"], hit["imgvr_qcov"]) == (
        "UVIG_A",
        0.5,
    )  # the designated best target
    assert hit["imgvr_best_target_qualifies"] == "false"
    assert hit["imgvr_any_target_qualifies"] == "true"
    assert (hit["imgvr_qualifying_target_count"], hit["imgvr_qualifying_uvig"]) == (
        1,
        "UVIG_B",
    )
    # The taxonomy priority reads the designated best target, as before.
    rec = {**hit, "imgvr_lineage": "r__R;p__P", "genomad_class": "Unclassified"}
    assert source.choose_consensus(rec)[0] == "unclassified"
    # The thresholds are parameters: at 50% coverage the designated target qualifies too.
    loose = hits(tmp_path, lines, query_coverage_percent=50.0)
    assert (
        loose["imgvr_best_target_qualifies"],
        loose["imgvr_qualifying_target_count"],
    ) == ("true", 2)
    assert loose["imgvr_qualifying_uvig"] == "UVIG_A"


def genomad(lineage):
    return {f"genomad_{rank}": value for rank, value in source.parse_genomad_lineage(lineage).items()}


def phabox(lineage):
    parsed = source.parse_phabox_lineage(lineage)
    return {f"phabox_{rank}": value or "Unclassified" for rank, value in parsed.items()}


def test_two_tools_reaching_different_ranks_keep_the_priority_and_show_it():
    caudo = "Viruses;Duplodnaviria;Heunggongvirae;Uroviricota;Caudoviricetes;;"
    # PhaBOX's family is of another class, so it does not fill in geNomad's family (decision B4-D10;
    # with the same class it would, tests/test_taxonomy_family_fill.py).
    rec = {**genomad(caudo), **phabox("class:Megaviricetes;family:Mimiviridae")}
    chosen, _, taxonomy = source.choose_consensus(rec)
    # Unchanged priority: geNomad's class beats PhaBOX's family evidence.
    assert (chosen, taxonomy["family"]) == ("geNomAD", "Caudoviricetes_Unclassified")
    assert source.consensus_rank_evidence(rec, chosen) == {
        "consensus_rank": "class",
        "consensus_finer_rank_sources": "PhaBOX2:family",
    }
    # Both at family: nothing finer elsewhere.
    rec = {**genomad(caudo + "Peduoviridae"), **phabox("family:Straboviridae")}
    chosen = source.choose_consensus(rec)[0]
    assert source.consensus_rank_evidence(rec, chosen) == {
        "consensus_rank": "family",
        "consensus_finer_rank_sources": "",
    }
    # PhaBOX chosen (no geNomad class): its genus is the consensus rank.
    rec = {**genomad(""), **phabox("family:Straboviridae;genus:Tequatrovirus")}
    chosen = source.choose_consensus(rec)[0]
    assert (chosen, source.consensus_rank_evidence(rec, chosen)["consensus_rank"]) == (
        "PhaBOX2",
        "genus",
    )


def test_annotation_table_carries_the_target_and_rank_columns(tmp_path):
    (tmp_path / "catalog.fna").write_text(">v1\nACGT\n")
    (tmp_path / "phabox.tsv").write_text("Accession\tLineage\nv1\tfamily:PhageFamily\n")
    (tmp_path / "genomad.tsv").write_text("seq_name\tlineage\nv1\tViruses;realm;kingdom;phylum;class\n")
    (tmp_path / "imgvr.tsv").write_text(
        "\n".join(
            [
                hsp("u1|x", 99.0, 1, 2, 1, 2, 300, qlen=4, slen=4),  # best HSP, coverage 0.5
                hsp("u2|y", 98.0, 1, 4, 1, 4, 200, qlen=4, slen=4),  # full coverage
            ]
        )
        + "\n"
    )
    (tmp_path / "meta.tsv").write_text("UVIG\tTaxonomic classification\nu1\tr__R;p__P\nu2\tr__R;p__Q\n")
    files = {name: str(tmp_path / f"{name}.tsv") for name in ("phabox", "genomad", "imgvr")}
    files["imgvr_metadata"] = str(tmp_path / "meta.tsv")
    out = tmp_path / "out"
    result = subprocess.run(
        [
            sys.executable,
            str(SUMMARY),
            "--catalog",
            str(tmp_path / "catalog.fna"),
            *retained_input_args(files),
            "--out",
            str(out),
        ],
        capture_output=True,
        text=True,
    )
    assert result.returncode == 0, result.stderr
    with (out / "annotation.tsv").open() as handle:
        row = next(csv.DictReader(handle, delimiter="\t"))
    assert (row["imgvr_uvig"], row["imgvr_best_target_qualifies"]) == ("u1", "false")
    assert (row["imgvr_any_target_qualifies"], row["imgvr_qualifying_uvig"]) == (
        "true",
        "u2",
    )
    assert (row["consensus_source"], row["consensus_family"]) == (
        "geNomAD",
        "class_Unclassified",
    )
    assert (row["consensus_rank"], row["consensus_finer_rank_sources"]) == (
        "class",
        "PhaBOX2:family",
    )
