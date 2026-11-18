"""ICTV join: accessions match with and without a version, exact first, and one-to-many is shown (audit V24)."""

import csv
import importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    "reference_tools_v24", ROOT / "workflow/scripts/extensions/reference_tools.py"
)
ref = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(ref)

ICTV = (
    "Virus GENBANK accession\tSpecies\n"
    "MN908947\tSpecies unversioned\n"
    "NC_001416.1\tLambda v1\n"
    "OK000001.1\tVersion one\n"
    "OK000001.2\tVersion two\n"
    "AB000001.1\tDuplicate A\n"
    "AB000001.1\tDuplicate B\n"
)


def joined(tmp_path, keys):
    left, right, out = (tmp_path / name for name in ("left.tsv", "ictv.tsv", "joined.tsv"))
    left.write_text("votu\taccession\n" + "".join(f"v{i}\t{key}\n" for i, key in enumerate(keys)))
    right.write_text(ICTV)
    ref.join(left, right, "accession", "Virus GENBANK accession", out)
    with out.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def by_key(rows):
    found = {}
    for row in rows:
        found.setdefault(row["accession"], []).append(
            (row["ictv__Species"], row["ictv_match"], row["ictv_match_count"])
        )
    return found


def test_three_forms_of_an_accession(tmp_path):
    rows = by_key(joined(tmp_path, ["MN908947.3", "NC_001416", "NC_001416.1"]))
    # versioned left, unversioned ICTV
    assert rows["MN908947.3"] == [("Species unversioned", "accession_without_version", "1")]
    # unversioned left, versioned ICTV
    assert rows["NC_001416"] == [("Lambda v1", "accession_without_version", "1")]
    # identical keys
    assert rows["NC_001416.1"] == [("Lambda v1", "exact", "1")]


def test_exact_version_wins_over_other_versions(tmp_path):
    rows = by_key(joined(tmp_path, ["OK000001.2", "OK000001", "OK000001.3"]))
    assert rows["OK000001.2"] == [("Version two", "exact", "1")]
    assert rows["OK000001"] == [
        ("Version one", "accession_without_version", "2"),
        ("Version two", "accession_without_version", "2"),
    ]
    assert rows["OK000001.3"] == [
        ("Version one", "other_version", "2"),
        ("Version two", "other_version", "2"),
    ]


def test_one_to_many_rows_are_all_listed(tmp_path):
    rows = by_key(joined(tmp_path, ["AB000001.1", "ZZ999999"]))
    assert rows["AB000001.1"] == [("Duplicate A", "exact", "2"), ("Duplicate B", "exact", "2")]
    assert rows["ZZ999999"] == [("", "none", "0")]


def test_keys_that_are_not_accessions_match_only_exactly(tmp_path):
    left, right, out = (tmp_path / name for name in ("left.tsv", "ictv.tsv", "joined.tsv"))
    left.write_text("votu\tname\nv1\tPhage 1.2\n")
    right.write_text("name\tfamily\nPhage 1.3\tX\nPhage 1\tY\n")
    ref.join(left, right, "name", "name", out)
    rows = list(csv.DictReader(out.open(newline=""), delimiter="\t"))
    assert [(r["ictv__family"], r["ictv_match"]) for r in rows] == [("", "none")]
