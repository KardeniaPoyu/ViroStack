"""`compare` reads the real diversity output: NA Shannon of a zero-total sample is missing, not a crash (audit V23).

alpha.tsv is written by the module's own script (workflow/scripts/diversity/compute.py) from an
abundance matrix with a zero-total sample, a sample with all values and a constant (even) sample.
"""

import csv
import json
import math
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow/scripts"))
from control.config import ConfigError  # noqa: E402
from control.sensitivity import compare_runs, write_comparison  # noqa: E402

DIVERSITY = ROOT / "workflow/scripts/diversity/compute.py"


def diversity(run: Path, matrix: dict[str, list[float]], samples: list[str]) -> list[dict]:
    """Write the abundance and TPM tables and run the diversity script; returns alpha.tsv rows."""
    attempt = run / "provenance/attempts/a1"  # a run configured with breadth_filtered (unprefixed)
    attempt.mkdir(parents=True)
    (attempt / "record.json").write_text(json.dumps({"attempt": "a1", "state": "succeeded", "started": "t"}))
    parameters = {"default_policy": "breadth_filtered", "coverm_policies": []}
    modules = {
        "viral_abundance": {"enabled": True, "parameters": parameters},
        "viral_catalog": {"enabled": True, "parameters": {}},
        "viral_diversity": {"enabled": True, "parameters": {"policy": "default"}},
    }
    (attempt / "effective-config.json").write_text(json.dumps({"modules": modules}))
    # compare matches vOTUs by their representative sequences (audit V55): one distinct sequence each.
    catalog = run / "results/viral_catalog/representatives.fna"
    catalog.parent.mkdir(parents=True)
    catalog.write_text("".join(f">{votu}\n{'ACGT' * (index + 1)}\n" for index, votu in enumerate(matrix)))
    abundance = run / "results/viral_abundance/votu_tpm.tsv"
    abundance.parent.mkdir(parents=True)
    abundance.write_text(
        "vOTU\t"
        + "\t".join(samples)
        + "\n"
        + "".join(f"{votu}\t" + "\t".join(f"{v:g}" for v in values) + "\n" for votu, values in matrix.items())
    )
    (abundance.parent / "sample_mapping_summary.tsv").write_text(
        "sample_id\tretained_votu\n" + "".join(f"{sample}\t0\n" for sample in samples)
    )
    out = run / "results/viral_diversity"
    command = [
        sys.executable,
        str(DIVERSITY),
        "--abundance",
        str(abundance),
        "--policy",
        "explicit",
        "--pcoa-axes",
        "2",
        "--outdir",
        str(out),
        "--accumulation-permutations",
        "10",
        "--accumulation-seed",
        "1",
        "--core-thresholds",
        "0.5",
    ]
    result = subprocess.run(command, capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    with (out / "alpha.tsv").open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


SAMPLES = ["zero", "uneven", "even"]
MATRIX = {"v1": [0, 70, 25], "v2": [0, 20, 25], "v3": [0, 10, 25], "v4": [0, 0, 25]}


def test_zero_total_sample_has_na_shannon_and_is_left_out_of_the_mean(tmp_path):
    a, b = tmp_path / "a", tmp_path / "b"
    alpha = {row["sample"]: row for row in diversity(a, MATRIX, SAMPLES)}
    assert alpha["zero"]["shannon"] == "NA" and alpha["zero"]["state"] == "not_applicable"
    assert math.isclose(float(alpha["even"]["shannon"]), math.log(4))  # constant vector: ln(4)
    diversity(b, MATRIX, SAMPLES)
    result = compare_runs(a, b)
    expected = round((float(alpha["uneven"]["shannon"]) + math.log(4)) / 2, 4)
    assert result["mean_shannon"] == [expected, expected]
    assert result["samples"]["mean_shannon"] == [2, 2]
    assert result["samples"]["shannon_not_available"] == [1, 1]
    assert result["samples"]["mean_tpm"] == [3, 3]
    written = write_comparison(a, b, tmp_path / "out")
    assert json.loads(written[0].read_text())["samples"]["mean_shannon"] == [2, 2]
    assert "Shannon NA (zero total, left out) | 1, 1" in written[1].read_text()


def test_all_samples_with_values_use_every_sample(tmp_path):
    a, b = tmp_path / "a", tmp_path / "b"
    samples = ["uneven", "even"]
    matrix = {votu: values[1:] for votu, values in MATRIX.items()}
    diversity(a, matrix, samples)
    diversity(b, matrix, samples)
    result = compare_runs(a, b)
    assert result["samples"]["mean_shannon"] == [2, 2] and result["samples"]["shannon_not_available"] == [
        0,
        0,
    ]


def test_compare_cli_can_limit_all_statistics_to_shared_samples(tmp_path):
    a, b = tmp_path / "a", tmp_path / "b"
    matrix_a = {"v1": [15, 1], "v2": [10, 30], "v3": [5, 90]}
    matrix_b = {"v1": [15, 30], "v2": [10, 1], "v3": [5, 0]}
    alpha = diversity(a, matrix_a, ["common", "only_a"])
    diversity(b, matrix_b, ["common", "only_b"])
    result = subprocess.run(
        [
            sys.executable,
            str(ROOT / "scripts/pipeline.py"),
            "compare",
            "--run",
            str(a),
            "--run",
            str(b),
            "--samples",
            "shared",
            "--output",
            str(tmp_path / "comparison"),
        ],
        capture_output=True,
        text=True,
    )
    assert result.returncode == 0, result.stderr
    record = json.loads((tmp_path / "comparison/compare.json").read_text())
    assert record["sample_scope"] == "shared"
    assert record["samples"]["mean_tpm"] == [1, 1]
    expected = round(float(alpha[0]["shannon"]), 4)
    assert record["mean_shannon"] == [expected, expected]
    assert record["retained_votu_by_sample"] == [{"common": 0}, {"common": 0}]
    assert record["mean_tpm_spearman_shared"] == 1
    assert compare_runs(a, b)["mean_tpm_spearman_shared"] == -1


def test_shared_samples_do_not_turn_missing_tpm_into_zero(tmp_path):
    a, b = tmp_path / "a", tmp_path / "b"
    diversity(a, MATRIX, SAMPLES)
    diversity(b, MATRIX, SAMPLES)
    matrix = a / "results/viral_abundance/votu_tpm.tsv"
    matrix.write_text(matrix.read_text().replace("v4\t0\t0\t25", "v4\tNA\tNA\tNA"))
    result = compare_runs(a, b, sample_scope="shared")
    assert result["shared_votus"] == 4 and result["shared_votus_with_mean_tpm"] == 3


def test_only_zero_total_samples_give_no_mean(tmp_path):
    a, b = tmp_path / "a", tmp_path / "b"
    diversity(a, {"v1": [0, 0]}, ["z1", "z2"])
    diversity(b, MATRIX, SAMPLES)
    result = compare_runs(a, b)
    assert result["mean_shannon"][0] is None
    assert result["samples"]["mean_shannon"] == [0, 2] and result["samples"]["shannon_not_available"] == [
        2,
        1,
    ]


def test_a_malformed_value_is_a_coded_error(tmp_path):
    a, b = tmp_path / "a", tmp_path / "b"
    diversity(a, MATRIX, SAMPLES)
    diversity(b, MATRIX, SAMPLES)
    alpha = a / "results/viral_diversity/alpha.tsv"
    lines = alpha.read_text().splitlines()
    column = lines[0].split("\t").index("shannon")
    fields = lines[1].split("\t")
    fields[column] = "broken"
    alpha.write_text("\n".join([lines[0], "\t".join(fields), *lines[2:]]) + "\n")
    with pytest.raises(ConfigError) as caught:
        compare_runs(a, b)
    assert caught.value.code == "SEN002" and "broken" in str(caught.value)
