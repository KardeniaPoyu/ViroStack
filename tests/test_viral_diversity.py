"""viral_diversity: hand-computed fixtures, zero-total handling, PCoA recovery and the dry-run DAG."""

import json
import math
import shutil
import subprocess
import sys
from pathlib import Path

import pytest
import yaml

np = pytest.importorskip("numpy")

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow/scripts"))
from diversity import compute  # noqa: E402
from lib.tables import read_tsv  # noqa: E402

SCRIPT = ROOT / "workflow/scripts/diversity/compute.py"


def write_matrix(path, samples, rows):
    lines = ["vOTU\t" + "\t".join(samples)]
    lines += [name + "\t" + "\t".join(str(v) for v in values) for name, values in rows]
    path.write_text("\n".join(lines) + "\n")
    return path


def execute(matrix, outdir, axes=2, policy="primary"):
    command = [
        sys.executable,
        str(SCRIPT),
        "--abundance",
        str(matrix),
        "--policy",
        policy,
        "--pcoa-axes",
        str(axes),
        "--outdir",
        str(outdir),
    ]
    return subprocess.run(command, capture_output=True, text=True)


def table(path):
    return read_tsv(path)[1]


def test_alpha_hand_computed():
    assert compute.alpha(np.array([0.5, 0.5, 0.0])) == (2, pytest.approx(math.log(2)), pytest.approx(0.5))
    observed, shannon, simpson = compute.alpha(np.array([1.0, 0.0]))
    assert (observed, shannon, simpson) == (1, 0.0, 0.0)
    assert str(shannon) == "0.0"


def test_bray_curtis_properties():
    p = np.array([[0.5, 0.5, 0.0], [0.5, 0.5, 0.0], [0.0, 0.0, 1.0], [0.25, 0.25, 0.5]])
    d = compute.bray_curtis(p)
    assert np.array_equal(d, d.T)
    assert np.all(np.diag(d) == 0)
    assert d[0, 1] == 0
    assert d[0, 2] == pytest.approx(1.0)
    assert d[0, 3] == pytest.approx(0.5)


def test_relative_abundance_not_tpm_totals():
    # Unequal totals: Bray-Curtis on proportions, not on raw values (raw form would give 1/3).
    p, totals = compute.relative_abundance(np.array([[1.0, 1.0], [2.0, 2.0]]))
    assert compute.bray_curtis(p)[0, 1] == 0
    assert list(totals) == [2.0, 4.0]


def test_pcoa_recovers_collinear_points_up_to_sign():
    points = np.array([0.0, 1.0, 2.0])
    d = np.abs(points[:, None] - points[None, :])
    scores, values = compute.pcoa(d, 2)
    assert values[0] == pytest.approx(2.0)
    assert values[1:] == pytest.approx([0.0, 0.0], abs=1e-12)
    assert abs(scores[2, 0] - scores[0, 0]) == pytest.approx(2.0)
    assert abs(scores[1, 0] - scores[0, 0]) == pytest.approx(1.0)
    assert scores[:, 1] == pytest.approx([0.0, 0.0, 0.0])
    assert values.sum() == pytest.approx(2.0)


def test_end_to_end_outputs(tmp_path):
    matrix = write_matrix(
        tmp_path / "m.tsv",
        ["A", "B", "C"],
        [("v1", [1, 1, 0]), ("v2", [1, 1, 0]), ("v3", [0, 0, 5]), ("v4", [0, 2, 0])],
    )
    result = execute(matrix, tmp_path / "out")
    assert result.returncode == 0, result.stderr
    out = tmp_path / "out"
    alpha = {row["sample"]: row for row in table(out / "alpha.tsv")}
    assert alpha["A"]["observed_votus"] == "2"
    assert float(alpha["A"]["shannon"]) == pytest.approx(math.log(2))
    assert float(alpha["A"]["simpson"]) == pytest.approx(0.5)
    assert alpha["C"]["shannon"] == "0.0" and alpha["C"]["simpson"] == "0.0"
    header, rows = read_tsv(out / "bray_curtis.tsv")
    assert header == ["sample", "A", "B", "C"]
    assert float(rows[0]["B"]) == pytest.approx(0.5)
    status = json.loads((out / "status.json").read_text())
    assert status["state"] == "completed" and status["ordination"] == "completed"
    assert status["samples"] == 3 and status["valid_samples"] == 3 and status["votus"] == 4
    assert status["policy"] == "primary"
    eig = table(out / "pcoa_eigenvalues.tsv")
    assert len(eig) == 3
    assert sum(float(r["explained_fraction"]) for r in eig if float(r["eigenvalue"]) > 0) == pytest.approx(
        1.0
    )
    assert read_tsv(out / "pcoa_scores.tsv")[0] == ["sample", "PCoA1", "PCoA2", "state"]


def test_zero_total_sample_is_not_applicable_and_does_not_perturb_others(tmp_path):
    rows = [("v1", [3, 1, 2]), ("v2", [1, 4, 2]), ("v3", [0, 2, 6])]
    with_zero = write_matrix(
        tmp_path / "z.tsv", ["A", "Z", "B", "C"], [(n, [v[0], 0, v[1], v[2]]) for n, v in rows]
    )
    without = write_matrix(tmp_path / "w.tsv", ["A", "B", "C"], [(n, v) for n, v in rows])
    assert execute(with_zero, tmp_path / "oz").returncode == 0
    assert execute(without, tmp_path / "ow").returncode == 0
    alpha = {r["sample"]: r for r in table(tmp_path / "oz/alpha.tsv")}
    assert alpha["Z"]["state"] == "not_applicable"
    assert alpha["Z"]["observed_votus"] == alpha["Z"]["shannon"] == alpha["Z"]["simpson"] == "NA"
    assert alpha["Z"]["total_abundance"] == "0.0"
    _, bray = read_tsv(tmp_path / "oz/bray_curtis.tsv")
    zero_row = next(r for r in bray if r["sample"] == "Z")
    assert all(v == "NA" for k, v in zero_row.items() if k != "sample")
    assert all(r["Z"] == "NA" for r in bray)
    assert alpha["A"]["state"] == "completed"
    scores = {r["sample"]: r for r in table(tmp_path / "oz/pcoa_scores.tsv")}
    assert scores["Z"]["PCoA1"] == "NA" and scores["Z"]["state"] == "not_applicable"
    for name in ("A", "B", "C"):
        left = next(r for r in table(tmp_path / "oz/alpha.tsv") if r["sample"] == name)
        right = next(r for r in table(tmp_path / "ow/alpha.tsv") if r["sample"] == name)
        assert left == right
        assert {k: scores[name][k] for k in ("PCoA1", "PCoA2")} == {
            k: next(r for r in table(tmp_path / "ow/pcoa_scores.tsv") if r["sample"] == name)[k]
            for k in ("PCoA1", "PCoA2")
        }
    assert table(tmp_path / "oz/pcoa_eigenvalues.tsv") == table(tmp_path / "ow/pcoa_eigenvalues.tsv")
    inner = [{k: v for k, v in r.items() if k != "Z"} for r in bray if r["sample"] != "Z"]
    assert inner == table(tmp_path / "ow/bray_curtis.tsv")


def test_single_valid_sample_skips_ordination(tmp_path):
    matrix = write_matrix(tmp_path / "m.tsv", ["A", "Z"], [("v1", [2, 0]), ("v2", [3, 0])])
    assert execute(matrix, tmp_path / "out").returncode == 0
    status = json.loads((tmp_path / "out/status.json").read_text())
    assert status["state"] == "completed" and status["ordination"] == "not_applicable"
    assert read_tsv(tmp_path / "out/pcoa_scores.tsv") == (["sample", "PCoA1", "PCoA2", "state"], [])
    assert read_tsv(tmp_path / "out/pcoa_eigenvalues.tsv") == (
        ["axis", "eigenvalue", "explained_fraction"],
        [],
    )
    assert table(tmp_path / "out/alpha.tsv")[0]["state"] == "completed"


def test_no_features_is_empty_candidates(tmp_path):
    matrix = write_matrix(tmp_path / "m.tsv", ["A", "B"], [])
    assert execute(matrix, tmp_path / "out").returncode == 0
    status = json.loads((tmp_path / "out/status.json").read_text())
    assert status["state"] == "empty_candidates" and status["ordination"] == "not_applicable"
    assert {r["state"] for r in table(tmp_path / "out/alpha.tsv")} == {"not_applicable"}


@pytest.mark.parametrize(
    "bad,message",
    [
        ("-1", "not negative"),
        ("abc", "Non-numeric"),
        ("NA", "Non-numeric"),
        ("", "Non-numeric"),
        ("nan", "finite"),
        ("inf", "finite"),
    ],
)
def test_invalid_values_fail(tmp_path, bad, message):
    matrix = write_matrix(tmp_path / "m.tsv", ["A", "B"], [("v1", [1, bad]), ("v2", [2, 3])])
    result = execute(matrix, tmp_path / "out")
    assert result.returncode != 0 and message in result.stderr
    assert not (tmp_path / "out/status.json").exists()


def test_duplicate_samples_and_features_fail(tmp_path):
    dup_sample = write_matrix(tmp_path / "s.tsv", ["A", "A"], [("v1", [1, 2])])
    assert "duplicate" in execute(dup_sample, tmp_path / "o1").stderr
    dup_feature = write_matrix(tmp_path / "f.tsv", ["A", "B"], [("v1", [1, 2]), ("v1", [3, 4])])
    assert "duplicate" in execute(dup_feature, tmp_path / "o2").stderr


def test_pcoa_axes_beyond_samples_are_na(tmp_path):
    matrix = write_matrix(tmp_path / "m.tsv", ["A", "B"], [("v1", [1, 0]), ("v2", [0, 1])])
    assert execute(matrix, tmp_path / "out", axes=4).returncode == 0
    row = table(tmp_path / "out/pcoa_scores.tsv")[0]
    assert row["PCoA3"] == "NA" and row["PCoA4"] == "NA" and row["PCoA1"] != "NA"
    assert execute(matrix, tmp_path / "bad", axes=0).returncode != 0


def test_negative_eigenvalues_reported_as_is():
    # Distances violating the Euclidean embedding give a negative eigenvalue.
    d = np.array([[0, 1, 1, 1], [1, 0, 1, 1], [1, 1, 0, 1], [1, 1, 1, 0]], dtype=float)
    d[0, 1] = d[1, 0] = 0.1
    d[2, 3] = d[3, 2] = 3.0
    _, values = compute.pcoa(d, 2)
    assert values.min() < -1e-6


def test_independent_implementation_crosscheck():
    scipy_distance = pytest.importorskip("scipy.spatial.distance")
    rng = np.random.default_rng(7)
    values = rng.random((5, 12)) * (rng.random((5, 12)) > 0.3)
    values[:, 0] += 0.1
    p, _ = compute.relative_abundance(values)
    ours = compute.bray_curtis(p)
    theirs = scipy_distance.squareform(scipy_distance.pdist(p, "braycurtis"))
    assert ours == pytest.approx(theirs, abs=1e-12)
    try:
        from skbio.stats.ordination import pcoa as sk_pcoa
        from skbio import DistanceMatrix
    except ImportError:
        return
    expected = sk_pcoa(DistanceMatrix(ours), method="eigh").eigvals.to_numpy()
    _, values_ours = compute.pcoa(ours, 2)
    assert values_ours[:3] == pytest.approx(expected[:3], rel=1e-6)


# ---- dry-run DAG -------------------------------------------------------------------------------


def dry_run(tmp_path, parameters, extra_modules=None, reads=False):
    (tmp_path / "samples.tsv").write_text(
        "sample\tread1\tread2\tcontigs\nS1\t" + ("r1.fq\tr2.fq" if reads else "\t") + "\tassembly.fna\n"
    )
    for name in ("assembly.fna", "catalog.fna"):
        (tmp_path / name).write_text(">v1\nACGTACGT\n")
    for name in ("r1.fq", "r2.fq"):
        (tmp_path / name).write_text("@read\nACGT\n+\nIIII\n")
    write_matrix(tmp_path / "matrix.tsv", ["S1", "S2"], [("v1", [1, 2])])
    (tmp_path / "databases.yaml").write_text("{}\n")
    modules = {"viral_diversity": {"enabled": True, "parameters": parameters}}
    modules.update(extra_modules or {})
    config = {
        "schema_version": 1,
        "defaults_contract": 4,
        "project": {"id": "fixture", "root": str(tmp_path)},
        "assay": "metagenome",
        "samples": "samples.tsv",
        "run": {"directory": "runs/a"},
        "databases": "databases.yaml",
        "inputs": {"viral_catalog": "catalog.fna"},
        "modules": modules,
    }
    path = tmp_path / "config.yaml"
    path.write_text(yaml.safe_dump(config))
    command = shutil.which("snakemake")
    if not command:
        pytest.skip("Snakemake is not installed")
    return subprocess.run(
        [
            command,
            "-s",
            str(ROOT / "workflow/Snakefile"),
            "--configfile",
            str(path),
            "--directory",
            str(tmp_path / "runs/a"),
            "--runtime-source-cache-path",
            str(tmp_path / "cache"),
            "--cores",
            "1",
            "--rerun-triggers",
            "mtime",
            "--dry-run",
            "--printshellcmds",
        ],
        capture_output=True,
        text=True,
    )


def test_dag_explicit_matrix(tmp_path):
    result = dry_run(tmp_path, {"abundance": "matrix.tsv"})
    assert result.returncode == 0, result.stdout + result.stderr
    assert "rule viral_diversity" in result.stdout
    assert "--policy explicit" in result.stdout
    assert "summarize_viral_abundance" not in result.stdout


@pytest.mark.parametrize(
    "policy,name",
    [
        (None, "votu_tpm.tsv"),
        ("breadth_filtered", "votu_tpm.tsv"),
        ("primary", "coverm_primary/votu_tpm.tsv"),
        ("strict", "coverm_strict/votu_tpm.tsv"),
    ],
)
def test_dag_policy_selects_producer_matrix(tmp_path, policy, name):
    extra = {"viral_abundance": {"enabled": True, "parameters": {"coverm_policies": ["primary", "strict"]}}}
    result = dry_run(tmp_path, {} if policy is None else {"policy": policy}, extra, reads=True)
    assert result.returncode == 0, result.stdout + result.stderr
    assert "rule viral_diversity" in result.stdout
    block = result.stdout.split("rule viral_diversity")[1].split("\n\n")[0]
    inputs = [line for line in block.splitlines() if "input:" in line]
    assert inputs and inputs[0].strip().endswith(f"results/viral_abundance/{name}")


def test_dag_requires_a_matrix_and_valid_settings(tmp_path):
    missing = dry_run(tmp_path, {})
    assert missing.returncode != 0 and "requires viral_abundance or an explicit abundance" in (
        missing.stdout + missing.stderr
    )
    bad = dry_run(tmp_path, {"abundance": "matrix.tsv", "policy": "loose"})
    assert bad.returncode != 0 and "breadth_filtered, primary or strict" in bad.stdout + bad.stderr
    axes = dry_run(tmp_path, {"abundance": "matrix.tsv", "pcoa_axes": 0})
    assert axes.returncode != 0 and "positive integer" in axes.stdout + axes.stderr
