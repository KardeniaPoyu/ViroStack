"""CheckV region states and the host-flank rule without coordinates (decision B4-D8, audit V32).

* With a CheckV region table, ``checkv_region`` wrote ``viral`` both for a gene on a carrier without a
  host region and for a gene outside the host region of a provirus. It now separates four states:
  ``host_region`` (overlaps a host region), ``viral_region`` (on a carrier with a host region, outside
  it), ``no_host_region`` (CheckV marked none on the carrier) and ``not_checked`` (no region table).
* With only a quality table, a gene on a carrier with 2% CheckV contamination could be high confidence
  with ``checkv_region`` ``not_checked``, although it may sit in the host flank. Without host-region
  coordinates for its carrier, contamination above 0 now keeps a gene in review (reason
  ``checkv_contamination_without_host_coordinates``); contamination 0 changes nothing; NA changes nothing
  either and is written ``unknown`` in ``checkv_contamination_state``.
"""

import csv
import json
import subprocess
import sys
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = ROOT / "workflow/scripts/evidence"
AMG = yaml.safe_load((ROOT / "config/modules/amg_evidence.yaml").read_text())
EXACT = "exact_sequence_verified"
NEW_REASON = "checkv_contamination_without_host_coordinates"
CONTAMINATION = [
    "contig_id",
    "contig_length",
    "total_genes",
    "viral_genes",
    "host_genes",
    "provirus",
    "proviral_length",
    "host_length",
    "region_types",
    "region_lengths",
    "region_coords_bp",
    "region_coords_genes",
    "region_viral_genes",
    "region_host_genes",
]
# v1: provirus with a 200 bp host flank (CheckV contamination 2%); v2: no host region (0%);
# v3: CheckV contamination NA.
GENES = [
    ["g1", "v1", "20", "180", "M", "2", EXACT],  # in the host flank
    ["g2", "v1", "5000", "5600", "M", "2", EXACT],  # in the viral region
    ["g3", "v2", "100", "900", "M", "2", EXACT],  # carrier without a host region
    ["g4", "v3", "100", "900", "M", "2", EXACT],  # contamination unknown
]
QUALITY = {"v1": "2.0", "v2": "0.0", "v3": "NA"}
REGIONS = [
    ["v1", "10000", "12", "10", "2", "Yes", "9800", "200", "host,viral", "200,9800"]
    + ["1-200,201-10000", "1-2,3-12", "0,10", "2,0"],
    ["v2", "1000", "1", "1", "0", "No", *["NA"] * 8],
    ["v3", "1000", "1", "1", "0", "No", *["NA"] * 8],
]


def write(path, fields, rows):
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(fields)
        writer.writerows(rows)
    return path


def read(path):
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def run(tmp_path, regions=None, quality=QUALITY, name="amg"):
    annotations = write(
        tmp_path / "annotations.tsv",
        ["", "scaffold", "start_position", "end_position", "amg_flags", "auxiliary_score", "context_status"],
        GENES,
    )
    checkv = write(
        tmp_path / "quality_summary.tsv",
        ["contig_id", "checkv_quality", "completeness", "contamination"],
        [[votu, "High-quality", "95", value] for votu, value in quality.items()],
    )
    abundance = write(tmp_path / "votu_tpm.tsv", ["vOTU", "S1"], [[votu, "5"] for votu in quality])
    table = write(tmp_path / "contamination.tsv", CONTAMINATION, regions) if regions else ""
    out = tmp_path / name
    command = [
        sys.executable,
        str(SCRIPTS / "guarded_evidence.py"),
        "amg",
        "--script",
        str(SCRIPTS / "build_joint_amg_evidence.py"),
        "--annotations",
        str(annotations),
        "--checkv",
        str(checkv),
        "--abundance",
        str(abundance),
        "--abundance-policy",
        "explicit",
        "--output",
        str(out / "genes.tsv"),
        "--votu-summary",
        str(out / "votu_summary.tsv"),
        "--qc-summary",
        str(out / "qc_summary.tsv"),
        "--carriers",
        str(out / "carrier_selection.tsv"),
        "--status",
        str(out / "status.json"),
        "--max-contamination",
        str(AMG["max_contamination"]),
        "--catalog=",
        f"--checkv-regions={table}",
        "--flags=",
        "--end-window",
        str(AMG["contig_end_window_bp"]),
        "--mobile-window",
        str(AMG["mobile_gene_window"]),
        "--mobile-pattern",
        AMG["mobile_gene_pattern"],
        "--demote-likely-bacterial",
        "false",
        "--likely-bacterial-carriers",
        "keep",
    ]
    result = subprocess.run(command, capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    genes = {row["start_position"] + "@" + row["scaffold"]: row for row in read(out / "genes.tsv")}
    return genes, json.loads((out / "status.json").read_text())


def test_region_table_separates_host_viral_and_no_host_region(tmp_path):
    genes, status = run(tmp_path, REGIONS)
    got = {key: (row["checkv_region"], row["evidence_tier"]) for key, row in genes.items()}
    # Before: host, viral, viral, viral (g4 is review for its unknown contamination either way).
    assert got == {
        "20@v1": ("host_region", "review"),
        "5000@v1": ("viral_region", "high_confidence"),
        "100@v2": ("no_host_region", "high_confidence"),
        "100@v3": ("no_host_region", "review"),
    }
    assert genes["20@v1"]["review_reason"] == "gene_in_checkv_host_region"
    assert status["checkv_region_genes"] == {
        "host_region": 1,
        "viral_region": 1,
        "no_host_region": 2,
        "not_checked": 0,
    }


def test_without_region_table_every_gene_is_not_checked(tmp_path):
    genes, status = run(tmp_path)
    assert {row["checkv_region"] for row in genes.values()} == {"not_checked"}
    assert status["checkv_regions"] == "not_checked" and status["checkv_region_genes"]["not_checked"] == 4


def test_without_coordinates_contamination_above_zero_is_review_and_zero_is_unchanged(tmp_path):
    genes, status = run(tmp_path)
    tiers = {key: (row["evidence_tier"], row["review_reason"]) for key, row in genes.items()}
    # Before: both v1 genes were high_confidence (2% passes max_contamination 5) with not_checked.
    assert tiers["20@v1"] == tiers["5000@v1"] == ("review", NEW_REASON)
    assert tiers["100@v2"] == ("high_confidence", "")  # contamination 0: unchanged
    assert status["genes_contamination_without_host_coordinates"] == 2
    assert {key: row["checkv_contamination_state"] for key, row in genes.items()} == {
        "20@v1": "above_zero",
        "5000@v1": "above_zero",
        "100@v2": "zero",
        "100@v3": "unknown",
    }


def test_unknown_contamination_keeps_the_tier_and_is_written_unknown(tmp_path):
    genes, status = run(tmp_path)
    gene = genes["100@v3"]
    # The tier other rules give (an unknown contamination is not "at most max_contamination"), and no
    # host-flank reason: the rule acts on contamination above 0 only.
    assert (gene["evidence_tier"], gene["review_reason"]) == ("review", "checkv_not_high_quality")
    assert gene["checkv_contamination"] == "NA" and gene["checkv_contamination_state"] == "unknown"
    assert status["genes_checkv_contamination_unknown"] == 1
    with_regions, _ = run(tmp_path, REGIONS, name="with_regions")
    assert (with_regions["100@v3"]["evidence_tier"], with_regions["100@v3"]["review_reason"]) == (
        "review",
        "checkv_not_high_quality",
    )


def test_carrier_without_marked_host_region_but_contamination_above_zero_is_review(tmp_path):
    # Quality and region tables that disagree (v2 2% contaminated, no host region marked): the gene has
    # no host-region coordinates, so the rule for genes without coordinates applies.
    genes, _ = run(tmp_path, REGIONS, quality={**QUALITY, "v2": "2.0"})
    gene = genes["100@v2"]
    assert (gene["checkv_region"], gene["evidence_tier"], gene["review_reason"]) == (
        "no_host_region",
        "review",
        NEW_REASON,
    )


def test_methods_state_the_rule_without_coordinates():
    from test_methods import run_config, settings, text

    supplied = settings("amg_evidence", quality_summary="q.tsv")
    rendered = text("amg_evidence", supplied, run_config(enabled=["catalog_quality"]))
    assert "without CheckV region coordinates, contamination of 0" in rendered
    regions = text("amg_evidence", settings("amg_evidence"), run_config(enabled=["catalog_quality"]))
    assert "contamination of 0 for a vOTU on which CheckV delimited none" in regions
