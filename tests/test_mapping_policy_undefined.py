"""`mapping_policy_sensitivity.tsv` writes NA with a reason where a statistic is undefined (audit V41).

Decision B5-D6: a ratio with a zero denominator, a correlation that cannot be computed (fewer than two
vOTUs, or ranks without variance) and the Jaccard index of two empty sets are `NA`, each with a reason
column; they were written as 0 or 1. Each case runs the real script (`abundance/compare_policies.py`)
on small primary and strict matrices; defined values are checked against numbers worked out by hand.
"""

import csv
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "workflow/scripts/abundance/compare_policies.py"
REASONS = ("strict_over_primary_reason", "detected_jaccard_reason", "spearman_tpm_reason")


def compare(tmp_path, primary, strict):
    """Run the script on {vOTU: [value per sample]} matrices; rows of the output by sample."""
    samples = [f"S{index + 1}" for index in range(len(next(iter(primary.values()))))]
    paths = {}
    for name, matrix in (("primary", primary), ("strict", strict)):
        path = tmp_path / f"{name}.tsv"
        lines = ["\t".join(["vOTU", *samples])]
        lines += ["\t".join([votu, *map(str, values)]) for votu, values in matrix.items()]
        path.write_text("\n".join(lines) + "\n")
        paths[name] = path
    output = tmp_path / "sensitivity.tsv"
    command = [sys.executable, str(SCRIPT), "--primary", str(paths["primary"])]
    command += ["--strict", str(paths["strict"]), "--output", str(output)]
    result = subprocess.run(command, capture_output=True, text=True)
    assert result.returncode == 0, result.stdout + result.stderr
    with output.open(newline="") as handle:
        return {row["sample_id"]: row for row in csv.DictReader(handle, delimiter="\t")}


def test_no_detection_on_either_side_is_na_not_zero_or_one(tmp_path):
    row = compare(tmp_path, {"v1": [0], "v2": [0]}, {"v1": [0], "v2": [0]})["S1"]
    assert (row["primary_detected"], row["strict_detected"]) == ("0", "0")
    assert row["strict_over_primary"] == "NA" and row["strict_over_primary_reason"] == "no_primary_detection"
    assert row["detected_jaccard"] == "NA" and row["detected_jaccard_reason"] == "both_sets_empty"
    assert row["spearman_tpm"] == "NA" and row["spearman_tpm_reason"] == "both_sets_empty"


def test_tied_values_without_variance_have_no_rank_correlation(tmp_path):
    rows = compare(tmp_path, {"v1": [5, 5], "v2": [5, 1]}, {"v1": [3, 1], "v2": [3, 2]})
    # S1: ties on both sides; S2: primary has variance, strict ranks too: defined.
    assert rows["S1"]["spearman_tpm"] == "NA" and rows["S1"]["spearman_tpm_reason"] == "no_rank_variance"
    assert rows["S2"]["spearman_tpm"] == "-1.000000" and rows["S2"]["spearman_tpm_reason"] == ""
    # The other statistics of S1 are defined: both sets are {v1, v2}.
    assert rows["S1"]["strict_over_primary"] == "1.000000" and rows["S1"]["detected_jaccard"] == "1.000000"


def test_ties_on_one_side_only_are_not_a_zero_correlation(tmp_path):
    row = compare(tmp_path, {"v1": [5], "v2": [5]}, {"v1": [1], "v2": [2]})["S1"]
    assert row["spearman_tpm"] == "NA" and row["spearman_tpm_reason"] == "no_rank_variance"


def test_a_single_detected_votu_has_no_correlation(tmp_path):
    row = compare(tmp_path, {"v1": [4], "v2": [0]}, {"v1": [2], "v2": [0]})["S1"]
    assert row["spearman_tpm"] == "NA" and row["spearman_tpm_reason"] == "fewer_than_2_votus"
    assert row["strict_over_primary"] == "1.000000" and row["detected_jaccard"] == "1.000000"


def test_strict_detections_without_primary_ones(tmp_path):
    row = compare(tmp_path, {"v1": [0], "v2": [0]}, {"v1": [3], "v2": [0]})["S1"]
    assert row["strict_over_primary"] == "NA" and row["strict_over_primary_reason"] == "no_primary_detection"
    # One set empty, the other not: the Jaccard index is defined, 0 / 1.
    assert row["detected_jaccard"] == "0.000000" and row["detected_jaccard_reason"] == ""


def test_defined_values_are_unchanged(tmp_path):
    # Hand-worked: detected primary {v1, v2, v3}, strict {v1, v2}; ratio 2/3, Jaccard 2/3.
    # Ranks over the union: primary (1, 2, 3), strict (2, 3, 1); covariance -1 over variance 2: -0.5.
    row = compare(tmp_path, {"v1": [1], "v2": [2], "v3": [3]}, {"v1": [2], "v2": [3], "v3": [0]})["S1"]
    assert row["strict_over_primary"] == "0.666667" and row["detected_jaccard"] == "0.666667"
    assert row["spearman_tpm"] == "-0.500000"
    assert all(row[reason] == "" for reason in REASONS)
