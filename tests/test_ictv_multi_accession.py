"""ICTV join: a cell listing several accessions is matched by each of them (audit V24, decision B4-D16 (2)).

The VMR lists the segments of a multipartite virus in one accession cell ("DNA-A: AJ457824; DNA-B:
AJ457825", "L: KX852316; M: KX852317; S: KX852318"). Batch 3 matched keys with and without versions but
compared such a cell as one string, so no single segment accession found it. Now the cell is split
into its accessions (segment labels dropped), each can match exactly, without a version on one side or
with another version, and ``ictv_matched_accession`` names the accession that matched.
"""

import csv
import importlib.util
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    "reference_tools_multi", ROOT / "workflow/scripts/extensions/reference_tools.py"
)
ref = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(ref)

ICTV = (
    "Virus GENBANK accession\tSpecies\n"
    "DNA-A: AJ457824; DNA-B: AJ457825.2\tBipartite begomovirus\n"
    "L: KX852316.1; M: KX852317.1; S: KX852318.1\tTripartite bunyavirus\n"
    "MK000001, MK000002\tUnlabelled pair\n"
    "OQ000001.1; OQ000001.2\tTwo versions in one cell\n"
    "AB000001 (partial)\tA note, not a list\n"
    "NC_001416.1\tLambda\n"
)


def joined(tmp_path, keys):
    left, right, out = (tmp_path / name for name in ("left.tsv", "ictv.tsv", "joined.tsv"))
    left.write_text("votu\taccession\n" + "".join(f"v{i}\t{key}\n" for i, key in enumerate(keys)))
    right.write_text(ICTV)
    ref.join(left, right, "accession", "Virus GENBANK accession", out)
    with out.open(newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    found = {}
    for row in rows:
        found.setdefault(row["accession"], []).append(
            (row["ictv__Species"], row["ictv_match"], row["ictv_match_count"], row["ictv_matched_accession"])
        )
    return found


def test_each_segment_accession_finds_its_cell(tmp_path):
    rows = joined(tmp_path, ["AJ457824", "AJ457825.2", "KX852317.1", "MK000002"])
    assert rows["AJ457824"] == [("Bipartite begomovirus", "exact", "1", "AJ457824")]
    assert rows["AJ457825.2"] == [("Bipartite begomovirus", "exact", "1", "AJ457825.2")]
    assert rows["KX852317.1"] == [("Tripartite bunyavirus", "exact", "1", "KX852317.1")]
    assert rows["MK000002"] == [("Unlabelled pair", "exact", "1", "MK000002")]


def test_a_segment_with_another_version_still_matches_and_is_labelled(tmp_path):
    rows = joined(tmp_path, ["AJ457824.1", "AJ457825", "KX852318.3", "AJ457825.1"])
    assert rows["AJ457824.1"] == [("Bipartite begomovirus", "accession_without_version", "1", "AJ457824")]
    assert rows["AJ457825"] == [("Bipartite begomovirus", "accession_without_version", "1", "AJ457825.2")]
    assert rows["KX852318.3"] == [("Tripartite bunyavirus", "other_version", "1", "KX852318.1")]
    assert rows["AJ457825.1"] == [("Bipartite begomovirus", "other_version", "1", "AJ457825.2")]


def test_one_row_per_ictv_row_and_the_whole_cell_still_matches(tmp_path):
    rows = joined(tmp_path, ["OQ000001", "OQ000001.3", "L: KX852316.1; M: KX852317.1; S: KX852318.1"])
    # Two pieces of one cell match: the ICTV row is listed once, with both pieces.
    assert rows["OQ000001"] == [
        ("Two versions in one cell", "accession_without_version", "1", "OQ000001.1;OQ000001.2")
    ]
    assert rows["OQ000001.3"] == [("Two versions in one cell", "other_version", "1", "OQ000001.1;OQ000001.2")]
    whole = "L: KX852316.1; M: KX852317.1; S: KX852318.1"
    assert rows[whole] == [("Tripartite bunyavirus", "exact", "1", whole)]


def test_cells_that_are_not_accession_lists_stay_whole(tmp_path):
    assert ref.cell_accessions("AB000001 (partial)") == ["AB000001 (partial)"]
    assert ref.cell_accessions("NC_001416.1") == ["NC_001416.1"]
    assert ref.cell_accessions("Escherichia phage T4, strain X") == ["Escherichia phage T4, strain X"]
    assert ref.cell_accessions("DNA-A: AJ457824; DNA-B: AJ457825.2") == ["AJ457824", "AJ457825.2"]
    rows = joined(tmp_path, ["AB000001", "NC_001416"])
    assert rows["AB000001"] == [("", "none", "0", "")]
    assert rows["NC_001416"] == [("Lambda", "accession_without_version", "1", "NC_001416.1")]


def test_methods_text_names_the_split():
    sys.path.insert(0, str(ROOT / "workflow/scripts"))
    from control.config import load_module_defaults
    from control.methods import paragraph

    settings = load_module_defaults(ROOT)["reference_annotation"]
    settings["ictv_join"]["enabled"] = True
    text = paragraph("reference_annotation", settings, {})
    assert "several accessions" in text and "the accession that matched" in text
