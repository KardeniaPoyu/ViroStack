"""A geNomad call without a family takes PhaBOX's family when the two agree at class (decision B4-D10).

The taxonomy priority (IMG/VR above both thresholds, else geNomad with a class, else PhaBOX with a
family) is unchanged. Before, geNomad's ``CLASS_Unclassified`` family stood even when PhaBOX named a
family of the same class. Now PhaBOX's family fills in when PhaBOX's own lineage names geNomad's class;
``consensus_family_source`` names the tool behind the family and ``phabox_family_check`` the outcome of
the class check. A PhaBOX family without a class in its lineage, or a disagreeing order, is not taken.
"""

import csv
import subprocess
import sys
from pathlib import Path

from retained_summary_test_support import retained_input_args

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow/scripts"))
from summary import source_extensions  # noqa: E402
from tables import source_functions as source  # noqa: E402

SUMMARY = ROOT / "modules/result_summary/scripts/retained_build.py"
CAUDO = "Viruses;Duplodnaviria;Heunggongvirae;Uroviricota;Caudoviricetes;;"
# PhaBOX2 writes its lineage with rank labels (as in its final_prediction_summary.tsv).
PHABOX_STRABO = (
    "acellular root:Viruses;realm:Duplodnaviria;kingdom:Heunggongvirae;phylum:Uroviricota;"
    "class:Caudoviricetes;family:Straboviridae;genus:Tequatrovirus"
)


def genomad(lineage):
    return {f"genomad_{rank}": value for rank, value in source.parse_genomad_lineage(lineage).items()}


def phabox(lineage):
    parsed = source.parse_phabox_lineage(lineage)
    return {f"phabox_{rank}": value or "Unclassified" for rank, value in parsed.items()}


def consensus(rec):
    chosen, confidence, taxonomy = source.choose_consensus(rec)
    return (
        chosen,
        confidence,
        taxonomy,
        source.consensus_family_evidence(rec, chosen, taxonomy),
    )


def test_class_only_genomad_takes_a_phabox_family_of_the_same_class():
    rec = {**genomad(CAUDO), **phabox(PHABOX_STRABO)}
    chosen, confidence, taxonomy, family = consensus(rec)
    # Before: ("geNomAD", "Caudoviricetes_Unclassified"), the PhaBOX family only listed as finer evidence.
    assert (chosen, confidence) == ("geNomAD", "medium")
    assert (taxonomy["class"], taxonomy["family"]) == (
        "Caudoviricetes",
        "Straboviridae",
    )
    # Only the family is taken: geNomad's order filler stays, the genus is the family's filler.
    assert (taxonomy["order"], taxonomy["genus"]) == (
        "Caudoviricetes_Unclassified",
        "Straboviridae_Unclassified",
    )
    assert family == {
        "consensus_family_source": "PhaBOX2",
        "phabox_family_check": "taken",
    }
    assert source.consensus_rank_evidence(rec, chosen) == {
        "consensus_rank": "family",
        "consensus_finer_rank_sources": "PhaBOX2:genus",
    }


def test_a_phabox_family_of_another_class_is_not_taken():
    rec = {**genomad(CAUDO), **phabox("class:Megaviricetes;family:Mimiviridae")}
    chosen, _, taxonomy, family = consensus(rec)
    assert (chosen, taxonomy["family"]) == ("geNomAD", "Caudoviricetes_Unclassified")
    assert family == {
        "consensus_family_source": "none",
        "phabox_family_check": "class_conflict",
    }
    assert source.consensus_rank_evidence(rec, chosen)["consensus_finer_rank_sources"] == "PhaBOX2:family"


def test_a_genomad_family_is_kept_whatever_phabox_says():
    rec = {**genomad(CAUDO + "Peduoviridae"), **phabox(PHABOX_STRABO)}
    chosen, _, taxonomy, family = consensus(rec)
    assert (chosen, taxonomy["family"], taxonomy["genus"]) == (
        "geNomAD",
        "Peduoviridae",
        "Peduoviridae_Unclassified",
    )
    assert family == {"consensus_family_source": "geNomAD", "phabox_family_check": ""}


def test_no_class_to_check_against_or_a_different_order_keeps_genomad():
    # PhaBOX names a family but no class (ICTV places Bicaudaviridae in no class).
    rec = {**genomad(CAUDO), **phabox("acellular root:Viruses;family:Bicaudaviridae")}
    assert consensus(rec)[2]["family"] == "Caudoviricetes_Unclassified"
    assert consensus(rec)[3]["phabox_family_check"] == "phabox_no_class"
    # geNomad stops above class (its class is the filler Uroviricota_Unclassified).
    rec = {
        **genomad("Viruses;Duplodnaviria;Heunggongvirae;Uroviricota;;;"),
        **phabox(PHABOX_STRABO),
    }
    chosen, _, taxonomy, family = consensus(rec)
    assert (chosen, taxonomy["family"]) == ("geNomAD", "Uroviricota_Unclassified")
    assert family == {
        "consensus_family_source": "none",
        "phabox_family_check": "genomad_no_class",
    }
    # Same class, but both name an order and the orders differ.
    rec = {
        **genomad(CAUDO[:-1] + "Crassvirales;"),
        **phabox("class:Caudoviricetes;order:Other;family:F"),
    }
    assert consensus(rec)[2]["family"] == "Crassvirales_Unclassified"
    assert consensus(rec)[3]["phabox_family_check"] == "order_conflict"
    # Same class and the same order: taken.
    rec = {
        **genomad(CAUDO[:-1] + "Crassvirales;"),
        **phabox("class:Caudoviricetes;order:Crassvirales;family:F"),
    }
    assert (consensus(rec)[2]["family"], consensus(rec)[3]["phabox_family_check"]) == (
        "F",
        "taken",
    )


def test_other_sources_name_their_own_family():
    imgvr = {
        "imgvr_pident": "99",
        "imgvr_qcov": "0.9",
        "imgvr_lineage": "r__R;c__C;f__F",
    }
    rec = {**imgvr, **genomad(CAUDO), **phabox(PHABOX_STRABO)}
    assert consensus(rec)[0] == "IMGVR_strict"
    assert consensus(rec)[3] == {
        "consensus_family_source": "IMGVR_strict",
        "phabox_family_check": "",
    }
    rec = {**genomad(""), **phabox(PHABOX_STRABO)}
    assert consensus(rec)[3] == {
        "consensus_family_source": "PhaBOX2",
        "phabox_family_check": "",
    }
    assert consensus({**genomad(""), **phabox("")})[3]["consensus_family_source"] == "none"


def test_taxonomy_composition_names_the_family_source():
    row = {
        "consensus_source": "geNomAD",
        "consensus_family": "Straboviridae",
        "consensus_genus": "Straboviridae_Unclassified",
        "consensus_family_source": "PhaBOX2",
    }
    assert source_extensions.classify_taxonomy(row, "family") == (
        "Straboviridae",
        "classified_by_PhaBOX2",
    )
    assert source_extensions.classify_taxonomy(row, "genus") == (
        "Straboviridae_Unclassified",
        "classified_by_PhaBOX2",
    )
    row = dict(
        row,
        consensus_family="Peduoviridae",
        consensus_genus="G",
        consensus_family_source="geNomAD",
    )
    assert source_extensions.classify_taxonomy(row, "genus") == (
        "G",
        "classified_by_geNomAD",
    )


def test_annotation_table_carries_the_family_and_its_source(tmp_path):
    (tmp_path / "catalog.fna").write_text(">v1\nACGT\n>v2\nACGT\n>v3\nACGT\n")
    (tmp_path / "phabox.tsv").write_text(
        "Accession\tLineage\n"
        f"v1\t{PHABOX_STRABO}\n"
        "v2\tacellular root:Viruses;realm:Varidnaviria;class:Megaviricetes;family:Mimiviridae\n"
        f"v3\t{PHABOX_STRABO}\n"
    )
    (tmp_path / "genomad.tsv").write_text(
        f"seq_name\tlineage\nv1\t{CAUDO}\nv2\t{CAUDO}\nv3\t{CAUDO}Peduoviridae\n"
    )
    files = {name: str(tmp_path / f"{name}.tsv") for name in ("phabox", "genomad")}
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
        rows = {row["votu"]: row for row in csv.DictReader(handle, delimiter="\t")}
    columns = (
        "consensus_source",
        "consensus_family",
        "consensus_family_source",
        "phabox_family_check",
    )
    assert [tuple(rows[v][c] for c in columns) for v in ("v1", "v2", "v3")] == [
        ("geNomAD", "Straboviridae", "PhaBOX2", "taken"),
        ("geNomAD", "Caudoviricetes_Unclassified", "none", "class_conflict"),
        ("geNomAD", "Peduoviridae", "geNomAD", ""),
    ]
    assert rows["v1"]["consensus_rank"] == "family"


def test_methods_text_names_the_family_fill():
    from control.config import load_module_defaults
    from control.methods import paragraph

    text = paragraph("result_summary", load_module_defaults(ROOT)["result_summary"], {})
    assert "PhaBOX2's family was taken if PhaBOX2's lineage named the same class as geNomad" in text
