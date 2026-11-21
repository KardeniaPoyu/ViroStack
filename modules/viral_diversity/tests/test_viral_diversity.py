"""viral_diversity: hand-computed fixtures, zero-total handling, PCoA recovery and the dry-run DAG."""

import hashlib
import json
import math
import shutil
import subprocess
import sys
from pathlib import Path

import pytest
import yaml

np = pytest.importorskip("numpy")

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "workflow/scripts"))
from diversity import compute, incidence  # noqa: E402
from lib.tables import read_tsv  # noqa: E402

SCRIPT = ROOT / "workflow/scripts/diversity/compute.py"


def write_matrix(path, samples, rows):
    lines = ["vOTU\t" + "\t".join(samples)]
    lines += [name + "\t" + "\t".join(str(v) for v in values) for name, values in rows]
    path.write_text("\n".join(lines) + "\n")
    return path


def execute(
    matrix,
    outdir,
    axes=2,
    policy="primary",
    permutations=50,
    seed=7,
    thresholds="0.5,0.8,1.0",
    *,
    bundle=None,
):
    command = [
        sys.executable,
        str(SCRIPT),
        "--abundance",
        str(matrix),
        "--policy",
        policy,
        "--pcoa-axes",
        str(axes),
        "--accumulation-permutations",
        str(permutations),
        "--accumulation-seed",
        str(seed),
        "--core-thresholds",
        thresholds,
        "--outdir",
        str(outdir),
    ]
    if bundle is not None:
        command.extend(("--abundance-set", json.dumps(bundle)))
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


@pytest.mark.parametrize("policy", ["breadth_filtered", "primary", "strict", "explicit"])
def test_every_policy_the_rule_passes_is_accepted_and_recorded(tmp_path, policy):
    # The rule passes the viral_abundance policy whose matrix it read (or "explicit"); the script
    # refused breadth_filtered, the default policy of earlier releases, with an argparse error.
    matrix = write_matrix(tmp_path / "m.tsv", ["A", "B"], [("v1", [1, 2]), ("v2", [3, 0])])
    result = execute(matrix, tmp_path / "out", policy=policy)
    assert result.returncode == 0, result.stderr
    assert json.loads((tmp_path / "out/status.json").read_text())["policy"] == policy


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


# ---- incidence-based tables ----------------------------------------------------------------------


def presence(columns):
    """Samples-by-features boolean matrix from per-feature strings such as '1100' (one char per sample)."""
    return np.array([[ch == "1" for ch in column] for column in columns]).T


def test_richness_estimators_hand_computed():
    # S=6, Q1=2 (f2, f3), Q2=2 (f4, f5), n=4.
    row = incidence.richness_estimates(presence(["1111", "1000", "0100", "1100", "0011", "1110"]))
    assert (row["observed_votus"], row["q1"], row["q2"], row["n_samples"]) == (6, 2, 2, 4)
    assert row["chao2"] == pytest.approx(6 + 3 / 4 * 4 / 4)
    assert row["jackknife1"] == pytest.approx(7.5)
    assert row["jackknife2"] == pytest.approx(6 + 2 * 5 / 4 - 2 * 4 / 12)
    assert row["observed_fraction_of_chao2"] == pytest.approx(6 / 6.75)


def test_chao2_bias_corrected_when_no_doubletons():
    # n=3, S=4, Q1=3, Q2=0: Chao2 = 4 + (2/3) * 3*2/2 = 6; Jack1 = 4 + 3*2/3; Jack2 = 4 + 3*3/3.
    row = incidence.richness_estimates(presence(["111", "100", "010", "001"]))
    assert (row["q1"], row["q2"]) == (3, 0)
    assert row["chao2"] == pytest.approx(6.0)
    assert row["jackknife1"] == pytest.approx(6.0)
    assert row["jackknife2"] == pytest.approx(7.0)


def test_single_sample_estimators():
    row = incidence.richness_estimates(presence(["1", "1", "1"]))
    assert row["chao2"] == pytest.approx(3.0) and row["jackknife1"] == pytest.approx(3.0)
    assert row["jackknife2"] is None


def test_beta_partition_hand_computed():
    # A={1,2,3}, B={2,3,4}, C={1..5}: AB a=2 b=c=1; AC a=3 b=0 c=2; BC a=3 b=0 c=2.
    p = presence(["101", "111", "111", "011", "001"])
    sor, sim, sne = incidence.beta_partition(p)
    assert sor[0, 1] == pytest.approx(1 / 3) and sim[0, 1] == pytest.approx(1 / 3)
    assert sne[0, 1] == pytest.approx(0)
    assert sor[0, 2] == pytest.approx(0.25) and sim[0, 2] == pytest.approx(0)
    assert sne[0, 2] == pytest.approx(0.25)
    assert np.array_equal(sor, sor.T) and np.all(np.diag(sor) == 0) and np.all(np.diag(sne) == 0)
    assert sim + sne == pytest.approx(sor)
    # Multi-site: sum S_i = 11, S_T = 5; sum min = 1, sum(b+c) = 6.
    total = incidence.beta_multisite(p)
    assert total["beta_sim"] == pytest.approx(1 / 7)
    assert total["beta_sor"] == pytest.approx(1 / 3)
    assert total["beta_sne"] == pytest.approx(1 / 3 - 1 / 7)
    assert incidence.beta_multisite(p[:1]) is None


def test_beta_partition_extremes():
    sor, sim, sne = incidence.beta_partition(presence(["10", "01"]))
    assert (sor[0, 1], sim[0, 1], sne[0, 1]) == (1.0, 1.0, 0.0)
    sor, sim, sne = incidence.beta_partition(presence(["11", "11"]))
    assert (sor[0, 1], sim[0, 1], sne[0, 1]) == (0.0, 0.0, 0.0)


def test_beta_sorensen_matches_scipy_dice():
    scipy_distance = pytest.importorskip("scipy.spatial.distance")
    rng = np.random.default_rng(3)
    p = rng.random((6, 30)) > 0.6
    p[:, 0] = True
    sor, sim, sne = incidence.beta_partition(p)
    assert sor == pytest.approx(scipy_distance.squareform(scipy_distance.pdist(p, "dice")))
    assert sim + sne == pytest.approx(sor)


def test_accumulation_is_seeded_and_converges():
    p = presence(["1111", "1000", "0100", "1100", "0011", "1110"])
    first = incidence.accumulation(p, 200, 11)
    again = incidence.accumulation(p, 200, 11)
    other = incidence.accumulation(p, 200, 12)
    assert np.array_equal(first[0], again[0]) and np.array_equal(first[1], again[1])
    assert not np.array_equal(first[0], other[0])
    mean, spread = first
    assert mean[-1] == 6 and spread[-1] == 0
    # Expected curve in closed form: sum over vOTUs of 1 - C(n - f, k) / C(n, k).
    frequencies = p.sum(axis=0)
    exact = [sum(1 - math.comb(4 - f, k) / math.comb(4, k) for f in frequencies) for k in range(1, 5)]
    big = incidence.accumulation(p, 20000, 5)[0]
    assert big == pytest.approx(exact, abs=0.05)


def test_prevalence_and_core_hand_computed():
    values = np.array([[4.0, 1.0, 0.0], [4.0, 0.0, 0.0], [2.0, 0.0, 0.0], [0.0, 3.0, 5.0]])
    proportions, _ = compute.relative_abundance(values)
    rows = incidence.prevalence_table(["v1", "v2", "v3"], values > 0, proportions)
    assert [r["detected_samples"] for r in rows] == [3, 2, 1]
    assert [r["prevalence"] for r in rows] == [0.75, 0.5, 0.25]
    assert rows[0]["mean_relative_abundance"] == pytest.approx((0.8 + 1.0 + 1.0 + 0.0) / 4)
    assert rows[2]["max_relative_abundance"] == pytest.approx(5 / 8)
    members, summary = incidence.core_tables(rows, [0.5, 0.75, 1.0], 4, proportions)
    assert [(m["threshold"], m["votu"]) for m in members] == [(0.5, "v1"), (0.5, "v2"), (0.75, "v1")]
    assert [s["n_core_votus"] for s in summary] == [2, 1, 0]
    assert summary[1]["core_mean_relative_abundance"] == pytest.approx(rows[0]["mean_relative_abundance"])
    assert summary[2]["core_mean_relative_abundance"] == 0.0


def test_end_to_end_incidence_outputs_and_zero_total(tmp_path):
    rows = [("v1", [1, 2, 0, 1]), ("v2", [1, 0, 0, 1]), ("v3", [0, 3, 0, 0]), ("v4", [0, 0, 0, 4])]
    matrix = write_matrix(tmp_path / "m.tsv", ["A", "B", "Z", "C"], rows)
    first = execute(matrix, tmp_path / "o1")
    assert first.returncode == 0, first.stderr
    assert execute(matrix, tmp_path / "o2").returncode == 0
    out = tmp_path / "o1"
    for name in ("accumulation.tsv", "beta_sorensen.tsv", "prevalence.tsv", "core_votus.tsv"):
        assert (out / name).read_bytes() == (tmp_path / "o2" / name).read_bytes()
    curve = table(out / "accumulation.tsv")
    assert [r["n_samples"] for r in curve] == ["1", "2", "3"]  # Z is not a valid sample
    assert curve[-1]["votu_mean"] == "4.0" and curve[-1]["votu_sd"] == "0.0"
    assert {r["permutations"] for r in curve} == {"50"} and {r["seed"] for r in curve} == {"7"}
    estimate = table(out / "richness_estimates.tsv")[0]
    assert estimate["n_samples"] == "3" and estimate["observed_votus"] == "4"
    assert estimate["state"] == "completed" and (estimate["q1"], estimate["q2"]) == ("2", "1")
    assert float(estimate["chao2"]) == pytest.approx(4 + 2 / 3 * 4 / 2)
    sorensen = {r["sample"]: r for r in table(out / "beta_sorensen.tsv")}
    assert sorensen["Z"]["A"] == "NA" and sorensen["A"]["Z"] == "NA" and sorensen["A"]["A"] == "0.0"
    turnover = {r["sample"]: r for r in table(out / "beta_turnover.tsv")}
    nested = {r["sample"]: r for r in table(out / "beta_nestedness.tsv")}
    assert float(sorensen["A"]["B"]) == pytest.approx(float(turnover["A"]["B"]) + float(nested["A"]["B"]))
    multi = table(out / "beta_multisite.tsv")[0]
    assert float(multi["beta_sor"]) == pytest.approx(float(multi["beta_sim"]) + float(multi["beta_sne"]))
    prevalence = {r["votu"]: r for r in table(out / "prevalence.tsv")}
    assert prevalence["v1"]["detected_samples"] == "3" and float(prevalence["v1"]["prevalence"]) == 1.0
    assert float(prevalence["v3"]["prevalence"]) == pytest.approx(1 / 3)
    core = {(r["threshold"], r["votu"]) for r in table(out / "core_votus.tsv")}
    assert ("1.0", "v1") in core and ("0.5", "v2") in core and ("0.5", "v3") not in core
    summary = {r["threshold"]: r for r in table(out / "core_summary.tsv")}
    assert summary["1.0"]["n_core_votus"] == "1"
    status = json.loads((out / "status.json").read_text())
    assert status["accumulation_permutations"] == 50 and status["accumulation_seed"] == 7
    assert status["core_thresholds"] == [0.5, 0.8, 1.0]


def test_incidence_outputs_with_single_or_no_valid_sample(tmp_path):
    matrix = write_matrix(tmp_path / "m.tsv", ["A", "Z"], [("v1", [2, 0]), ("v2", [3, 0])])
    assert execute(matrix, tmp_path / "one").returncode == 0
    multi = table(tmp_path / "one/beta_multisite.tsv")[0]
    assert multi["state"] == "not_applicable" and multi["beta_sor"] == "NA"
    assert table(tmp_path / "one/richness_estimates.tsv")[0]["jackknife2"] == "NA"
    zero = write_matrix(tmp_path / "z.tsv", ["Z1", "Z2"], [("v1", [0, 0])])
    assert execute(zero, tmp_path / "none").returncode == 0
    assert table(tmp_path / "none/accumulation.tsv") == []
    assert table(tmp_path / "none/richness_estimates.tsv")[0]["state"] == "not_applicable"
    assert table(tmp_path / "none/prevalence.tsv")[0]["prevalence"] == "NA"
    assert table(tmp_path / "none/core_votus.tsv") == []


@pytest.mark.parametrize("thresholds", ["0", "1.5", "0.5,0.5", "x", ""])
def test_invalid_core_thresholds_fail(tmp_path, thresholds):
    matrix = write_matrix(tmp_path / "m.tsv", ["A", "B"], [("v1", [1, 2])])
    assert execute(matrix, tmp_path / "out", thresholds=thresholds).returncode != 0
    assert execute(matrix, tmp_path / "out", permutations=0).returncode != 0


# ---- dry-run DAG -------------------------------------------------------------------------------


def dry_run(tmp_path, parameters, extra_modules=None, reads=False, *, products=None, choice=None):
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
        "project": {"id": "fixture", "root": str(tmp_path)},
        "assay": "metagenome",
        "samples": "samples.tsv",
        "run": {"directory": "runs/a"},
        "databases": "databases.yaml",
        "inputs": {"viral_catalog": "catalog.fna"},
        "modules": modules,
    }
    if products is not None:
        config["inputs"]["products"] = products
    if choice is not None:
        config["inputs"]["abundance_set"] = choice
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
        (None, "coverm_primary/votu_tpm.tsv"),
        ("default", "coverm_primary/votu_tpm.tsv"),
        ("breadth_filtered", "breadth_filtered/votu_tpm.tsv"),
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


def test_dag_validates_incidence_settings(tmp_path):
    good = {"abundance": "matrix.tsv", "accumulation_permutations": 5, "core_prevalence_thresholds": [0.9]}
    ok = dry_run(tmp_path, good)
    assert ok.returncode == 0, ok.stdout + ok.stderr
    assert "--accumulation-permutations 5" in ok.stdout and "--core-thresholds 0.9" in ok.stdout
    assert "results/viral_diversity/core_votus.tsv" in ok.stdout
    for bad, message in (
        ({"accumulation_permutations": 0}, "accumulation_permutations"),
        ({"accumulation_seed": -1}, "accumulation_seed"),
        ({"core_prevalence_thresholds": [1.2]}, "core_prevalence_thresholds"),
        ({"core_prevalence_thresholds": []}, "core_prevalence_thresholds"),
    ):
        result = dry_run(tmp_path, {"abundance": "matrix.tsv", **bad})
        assert result.returncode != 0 and message in result.stdout + result.stderr


def saved_bundle(root, policy="primary"):
    root.mkdir()
    roles = ("counts", "tpm", "rpkm", "mean_depth")
    samples = ["B", "A", "empty"]
    signal = [("v2", ["3.0", "1.2e+0", "0"]), ("v1", ["1", "1.0", "-0.0"])]
    members = {}
    for role in roles:
        values = [("v2", [3, 2, 0]), ("v1", [1, 1, 0])] if role == "counts" else signal
        members[role] = write_matrix(root / f"{role}.tsv", samples, values).resolve()
    manifest = root / "set.json"
    manifest.write_text(
        json.dumps(
            {
                "metadata": {
                    "policy": policy,
                    "sample_ids": samples,
                    "file_sha256": {
                        role: hashlib.sha256(path.read_bytes()).hexdigest() for role, path in members.items()
                    },
                },
                "files": {role: path.name for role, path in members.items()},
            }
        )
    )
    return {role: str(path) for role, path in {"manifest": manifest.resolve(), **members}.items()}


@pytest.mark.parametrize("policy", ["explicit", "primary"])
def test_bundle_preserves_every_diversity_result_byte(tmp_path, policy):
    bundle = saved_bundle(tmp_path / "old-policy")
    matrix = Path(bundle["tpm"])
    raw, bound = tmp_path / "legacy", tmp_path / "typed"
    for output, spec in ((raw, None), (bound, bundle)):
        result = execute(matrix, output, policy=policy, bundle=spec)
        assert result.returncode == 0, result.stdout + result.stderr
    legacy_bytes = {path.name: path.read_bytes() for path in raw.iterdir()}
    typed_bytes = {path.name: path.read_bytes() for path in bound.iterdir()}
    assert len(typed_bytes) == 14
    assert typed_bytes == legacy_bytes


def test_bundle_rejects_drifted_members_even_when_they_are_not_the_tpm(tmp_path):
    bundle = saved_bundle(tmp_path / "saved")
    output = tmp_path / "out"
    depth = Path(bundle["mean_depth"])
    depth.write_bytes(depth.read_bytes().replace(b"1.2e+0", b"1.3e+0"))
    result = execute(Path(bundle["tpm"]), output, bundle=bundle)
    assert result.returncode and "bundle file digest differs for mean_depth" in result.stderr
    assert not output.exists()


def test_bundle_rejects_an_equal_bytes_matrix_with_the_wrong_binding(tmp_path):
    bundle = saved_bundle(tmp_path / "saved")
    duplicate = tmp_path / "not-the-bound-matrix.tsv"
    duplicate.write_bytes(Path(bundle["tpm"]).read_bytes())
    output = tmp_path / "out"
    result = execute(duplicate, output, bundle=bundle)
    assert result.returncode and "not the bound TPM member" in result.stderr
    assert not output.exists()


def test_dag_binds_a_saved_product_as_a_unit(tmp_path):
    bundle = saved_bundle(tmp_path / "saved")
    products = {"saved": {"type": "abundance_set@1", "files": {"manifest": bundle["manifest"]}}}
    result = dry_run(tmp_path, {}, products=products)
    assert result.returncode == 0, result.stdout + result.stderr
    block = result.stdout.split("rule viral_diversity:")[1].split("\n\n")[0]
    inputs = next(line for line in block.splitlines() if "input:" in line)
    assert set(inputs.split("input:", 1)[1].strip().split(", ")) == set(bundle.values())
    assert "--abundance-set" in result.stdout and "--policy explicit" in result.stdout
    assert "rule publish_abundance_set_product:" not in result.stdout


def test_dag_resolves_a_qualified_product_without_mixing_imports(tmp_path):
    candidates = {name: saved_bundle(tmp_path / name) for name in ("first", "second")}
    products = {
        name: {"type": "abundance_set@1", "files": {"manifest": data["manifest"]}}
        for name, data in candidates.items()
    }
    ambiguous = dry_run(tmp_path, {}, products=products)
    assert (
        ambiguous.returncode and "More than one abundance set source" in ambiguous.stdout + ambiguous.stderr
    )
    # The policy names the set for viral_diversity only; the run names the one every module reads.
    alone = dry_run(tmp_path, {"policy": "import.second"}, products=products)
    assert alone.returncode and "More than one abundance set source" in alone.stdout + alone.stderr
    for parameters in ({}, {"policy": "import.second"}):
        selected = dry_run(tmp_path, parameters, products=products, choice="import.second")
        assert selected.returncode == 0, selected.stdout + selected.stderr
        block = selected.stdout.split("rule viral_diversity:")[1].split("\n\n")[0]
        inputs = next(line for line in block.splitlines() if "input:" in line)
        assert set(inputs.split("input:", 1)[1].strip().split(", ")) == set(candidates["second"].values())
    conflict = dry_run(tmp_path, {"policy": "import.first"}, products=products, choice="import.second")
    assert conflict.returncode and "not an abundance set of the source" in conflict.stdout + conflict.stderr


def test_methods_describe_the_configured_typed_source():
    from control.methods import paragraph

    settings = yaml.safe_load((ROOT / "modules/viral_diversity/config.yaml").read_text())
    config = {
        "inputs": {"products": {"saved": {"type": "abundance_set@1", "files": {"manifest": "archive.json"}}}},
    }
    assert "TPM matrix of the imported abundance set (import.saved)" in paragraph(
        "viral_diversity", settings, {}, config
    )
    chosen = {**settings, "policy": "viral_abundance.strict"}
    assert "viral_abundance (strict policy)" in paragraph("viral_diversity", chosen, {}, config)
    named = {**settings, "policy": "import.saved"}
    assert "selected abundance set (import.saved)" in paragraph("viral_diversity", named, {}, config)
