"""iPHoP genus predictions: one vOTU, several candidate hosts (iPHoP lists them best first)."""

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow/scripts"))
from tables.source_functions import read_iphop  # noqa: E402

HEADER = "Virus\tAAI to closest RaFAH reference\tHost genus\tConfidence score\tList of methods\n"
FAMILY = "d__Bacteria;p__Pseudomonadota;c__Gammaproteobacteria;o__Pseudomonadales;f__Pseudomonadaceae"


def write(tmp_path, rows):
    path = tmp_path / "Host_prediction_to_genus_m90.tsv"
    path.write_text(HEADER + "".join("\t".join(row) + "\n" for row in rows))
    return path


def test_the_highest_confidence_candidate_is_the_host_and_every_candidate_is_kept(tmp_path):
    # Before the fix the last row (iPHoP's lowest-scoring candidate) was the host.
    path = write(
        tmp_path,
        [
            ["v1", "", f"{FAMILY};g__Pseudomonas", "99.60", "blast;99.00"],
            ["v1", "", f"{FAMILY};g__Pseudomonas_E", "99.00", "iPHoP-RF;95.00"],
            ["v1", "", f"{FAMILY};g__Azotobacter", "91.20", "iPHoP-RF;90.10"],
            ["v2", "40.1", "d__Archaea;p__Thermoproteota;g__TH1177", "91.10", "blast;93.50"],
        ],
    )
    hosts = read_iphop(path)
    assert hosts["v1"]["iphop_host_lineage"] == f"{FAMILY};g__Pseudomonas"
    assert hosts["v1"]["iphop_confidence_score"] == "99.60"
    assert hosts["v1"]["iphop_host_genus"] == "Pseudomonas"
    assert hosts["v1"]["iphop_candidate_count"] == "3"
    assert hosts["v1"]["iphop_candidates"].split(" | ") == [
        f"{FAMILY};g__Pseudomonas (99.60)",
        f"{FAMILY};g__Pseudomonas_E (99.00)",
        f"{FAMILY};g__Azotobacter (91.20)",
    ]
    assert hosts["v1"]["iphop_shared_lineage"] == FAMILY
    assert hosts["v2"]["iphop_candidate_count"] == "1"
    assert hosts["v2"]["iphop_shared_lineage"] == "d__Archaea;p__Thermoproteota;g__TH1177"


def test_the_score_decides_even_when_rows_are_not_sorted(tmp_path):
    path = write(
        tmp_path,
        [
            ["v1", "", f"{FAMILY};g__Azotobacter", "91.20", "x"],
            ["v1", "", f"{FAMILY};g__Pseudomonas", "99.60", "x"],
            ["v1", "", f"{FAMILY};g__Stutzerimonas", "99.60", "x"],
        ],
    )
    # Equal scores keep iPHoP's order: the first of them.
    assert read_iphop(path)["v1"]["iphop_host_lineage"] == f"{FAMILY};g__Pseudomonas"
