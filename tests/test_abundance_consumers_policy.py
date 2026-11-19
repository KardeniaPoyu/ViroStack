"""Tools that read a finished run take its own default abundance policy (goal audit-batch3 I1, after B3-D3).

B3-D3 made CoverM `primary` the default: a new run's consumers read `results/viral_abundance/
coverm_primary/`, while breadth_filtered (always computed) stays at the unprefixed names. `audit`,
`compare` (sensitivity), `scripts/acceptance.py` and `examples/mock15/compare.py` read the unprefixed
matrices, so for a new run they described another method than the one its results used. Each now
takes the policy from the run's recorded effective configuration through the workflow's resolver
(`control.config.recorded_abundance`; mock15's independent checker mirrors it and is compared with it
here). The fixtures here are runs of releases before B4-D5 (no breadth_filtered/ folder), so a run
configured with breadth_filtered reads the unprefixed files; runs of the per-policy folders and runs
that record no default policy are in tests/test_abundance_default_copies.py.

Every fixture writes different numbers into the two folders, so reading the wrong one fails.
"""

import hashlib
import importlib.util
import json
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow/scripts"))
from control import audit  # noqa: E402
from control import config  # noqa: E402
from control import sensitivity  # noqa: E402
from control.config import ConfigError  # noqa: E402


def load(name, relative):
    spec = importlib.util.spec_from_file_location(name, ROOT / relative)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


acceptance = load("i1_acceptance_policy", "scripts/acceptance.py")
acceptance_tests = load("i1_acceptance_fixture", "tests/test_acceptance.py")
mock15 = load("i1_mock15_compare", "examples/mock15/compare.py")
mock15_tests = load("i1_mock15_fixture", "tests/test_mock15_compare.py")

PRIMARY = {"default_policy": "primary", "coverm_policies": ["primary"]}
BREADTH = {"default_policy": "breadth_filtered", "coverm_policies": []}
# A release before abundance policies recorded neither key, and its own protocol (B4-D5 does not read
# these runs as breadth_filtered: their unprefixed matrices are CoverM primary).
PRE_POLICY = {
    "protocol": "bwa_coverm_primary_strict",
    "primary": {"identity_percent": 90, "aligned_percent": 75, "mapq": 0, "breadth_fraction": 0.75},
}
COVERM = "results/viral_abundance/coverm_primary"
UNPREFIXED = "results/viral_abundance"


def table(path, header, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join("\t".join(map(str, row)) for row in [header, *rows]) + "\n")


def record(run, parameters, enabled=True):
    """The run's latest attempt and the effective configuration it recorded."""
    attempt = run / "provenance/attempts/a1"
    attempt.mkdir(parents=True, exist_ok=True)
    (attempt / "record.json").write_text(
        json.dumps({"attempt": "a1", "state": "succeeded", "started": "2026-11-19T00:00:00Z"})
    )
    (run / "provenance/latest-attempt.json").write_text(json.dumps({"attempt": "a1"}))
    effective_path = attempt / "effective-config.json"
    effective = json.loads(effective_path.read_text()) if effective_path.is_file() else {"modules": {}}
    effective["modules"]["viral_abundance"] = {"enabled": enabled, "parameters": parameters}
    effective_path.write_text(json.dumps(effective))


def test_the_resolver_names_each_policys_files():
    assert config.abundance_file(PRIMARY, "tpm") == "coverm_primary/votu_tpm.tsv"
    assert config.abundance_file(BREADTH, "tpm") == "breadth_filtered/votu_tpm.tsv"
    strict = {"default_policy": "strict", "coverm_policies": ["primary", "strict"]}
    assert config.abundance_file(strict, "counts") == "coverm_strict/votu_counts_breadth_filtered.tsv"
    run = Path("/runs/r1")  # does not exist: no per-policy folders, read as a run of an earlier release
    assert config.recorded_abundance(
        {"modules": {"viral_abundance": {"enabled": True, "parameters": PRIMARY}}}, run, "summary"
    ) == (
        "primary",
        run / COVERM / "sample_mapping_summary.tsv",
    )
    assert config.recorded_abundance(
        {"modules": {"viral_abundance": {"enabled": True, "parameters": BREADTH}}}, run, "tpm"
    ) == ("breadth_filtered", run / UNPREFIXED / "votu_tpm.tsv")
    for effective, reason in (
        (None, "records no effective configuration"),
        ({"modules": {}}, "not enabled"),
        ({"modules": {"viral_abundance": {"enabled": True, "parameters": PRE_POLICY}}}, "bwa_coverm_primary"),
    ):
        with pytest.raises(ValueError, match=reason):
            config.recorded_abundance(effective, run, "tpm")


# ---------------------------------------------------------------- audit


def audit_run(tmp_path, parameters):
    run = tmp_path / "run"
    (run / "provenance").mkdir(parents=True)
    identity = {"assay": "metagenome", "samples": {"S1": {}, "S2": {}}}
    (run / "provenance/run.json").write_text(json.dumps({"scientific_identity": identity}))
    record(run, parameters)
    table(
        run / "results/contamination_flags/votu_flags.tsv",
        [
            "votu",
            "genomad_chromosome_score",
            "ribosomal_protein_genes",
            "likely_bacterial",
            "plasmid_like",
            "reason",
        ],
        [["v1", 0.9, 2, "true", "false", "x"], ["v2", 0.1, 0, "false", "false", ""]],
    )
    # CoverM primary: v1 carries 10 % of S1 (TPM below the breadth rule is 0, so S1 sums to 500,000).
    table(run / COVERM / "votu_tpm.tsv", ["vOTU", "S1", "S2"], [["v1", 50000, 0], ["v2", 450000, 1000000]])
    table(
        run / UNPREFIXED / "votu_tpm.tsv", ["vOTU", "S1", "S2"], [["v1", 250000, 0], ["v2", 750000, 1000000]]
    )
    return run


def flagged(run):
    return {finding.id: finding for finding in audit.audit(run, ROOT)}["non_viral_votus"].evidence


def test_audit_reads_the_tpm_of_a_run_configured_with_coverm_primary(tmp_path):
    evidence = flagged(audit_run(tmp_path, PRIMARY))
    assert evidence["tpm_share_of_flagged_by_sample"] == {"S1": 0.1, "S2": 0.0}
    assert (evidence["tpm_source"], evidence["tpm_policy"]) == (f"{COVERM}/votu_tpm.tsv", "primary")


def test_audit_reads_the_unprefixed_tpm_of_a_breadth_filtered_run(tmp_path):
    evidence = flagged(audit_run(tmp_path, BREADTH))
    assert evidence["tpm_share_of_flagged_by_sample"] == {"S1": 0.25, "S2": 0.0}
    assert evidence["tpm_source"] == f"{UNPREFIXED}/votu_tpm.tsv"


def test_audit_says_why_for_a_run_of_a_release_before_abundance_policies(tmp_path):
    evidence = flagged(audit_run(tmp_path, PRE_POLICY))
    assert "tpm_share_of_flagged_by_sample" not in evidence
    assert "protocol 'bwa_coverm_primary_strict'" in evidence["tpm_share_not_computed"]


# ---------------------------------------------------------------- compare (sensitivity)


def representatives(run, names):
    """The run's own catalog: one sequence per vOTU name (compare matches vOTUs by sequence, audit V55)."""
    effective_path = run / "provenance/attempts/a1/effective-config.json"
    effective = json.loads(effective_path.read_text())
    effective["modules"]["viral_catalog"] = {"enabled": True, "parameters": {}}
    effective_path.write_text(json.dumps(effective))
    lines = []
    for name in names:
        digest = hashlib.sha256(name.encode()).hexdigest()
        lines += [f">{name}", "".join("ACGT"[int(char, 16) % 4] for char in digest)]
    path = run / "results/viral_catalog/representatives.fna"
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(lines) + "\n")


def compared_run(root, parameters, tpm, retained):
    run = root
    record(run, parameters)
    representatives(run, tpm)
    coverm = parameters.get("default_policy") == "primary"
    folder = run / (COVERM if coverm else UNPREFIXED)
    table(folder / "votu_tpm.tsv", ["vOTU", "S1"], [[name, value] for name, value in tpm.items()])
    column = "breadth_retained_votu" if coverm else "retained_votu"
    table(folder / "sample_mapping_summary.tsv", ["sample_id", column], [["S1", retained]])
    return run


def test_compare_reads_each_runs_own_default_policy(tmp_path):
    a = compared_run(tmp_path / "a", PRIMARY, {"v1": 30, "v2": 20, "v3": 10}, 3)
    # Other numbers at the unprefixed names of A: never read for a primary run.
    table(a / UNPREFIXED / "votu_tpm.tsv", ["vOTU", "S1"], [["v9", 1]])
    b = compared_run(tmp_path / "b", BREADTH, {"v1": 60, "v2": 40}, 2)
    result = sensitivity.compare_runs(a, b)
    assert result["abundance_policy"] == ["primary", "breadth_filtered"]
    assert result["votus"] == [3, 2] and result["shared_votus"] == 2
    assert result["retained_votu_by_sample"] == [{"S1": 3}, {"S1": 2}]
    out = tmp_path / "out"
    sensitivity.write_comparison(a, b, out)
    assert "| Abundance policy read (A, B) | primary, breadth_filtered |" in (out / "compare.md").read_text()


def test_compare_refuses_a_run_of_a_release_before_abundance_policies(tmp_path):
    a = compared_run(tmp_path / "a", PRIMARY, {"v1": 1}, 1)
    b = compared_run(tmp_path / "b", PRE_POLICY, {"v1": 1}, 1)
    with pytest.raises(ConfigError, match="bwa_coverm_primary_strict") as refused:
        sensitivity.compare_runs(a, b)
    assert refused.value.code == "SEN003"


# ---------------------------------------------------------------- scripts/acceptance.py


def accepted_run(tmp_path, parameters):
    run = acceptance_tests.fake_run(tmp_path)
    record(run, parameters)
    results = run / "results"
    # Unprefixed breadth_filtered matrices that would fail if read for a CoverM run (v9 is not a vOTU).
    table(results / "viral_abundance/votu_tpm.tsv", ["votu", "S1", "S2"], [["v9", 1, 1]])
    return run


def checks(run, name):
    return [item for item in acceptance.build_report(run)["checks"] if item["check"] == name]


def test_acceptance_reads_coverm_primary_and_checks_tpm_at_most_1e6(tmp_path):
    run = accepted_run(tmp_path, PRIMARY)
    coverm = run / COVERM
    # S1: v1 fell below the breadth rule (TPM 0, not renormalised), so S1 sums to 600,000.
    table(coverm / "votu_tpm.tsv", ["vOTU", "S1", "S2"], [["v1", 0, 400000], ["v2", 600000, 600000]])
    table(coverm / "votu_counts_breadth_filtered.tsv", ["vOTU", "S1", "S2"], [["v1", 0, 8], ["v2", 12, 12]])
    table(coverm / "votu_rpkm.tsv", ["vOTU", "S1", "S2"], [["v1", 0, 2.5], ["v2", 3.1, 3.1]])
    [tpm] = checks(run, "tpm_sums_and_zero_counts")
    assert tpm["state"] == "PASS", tpm
    assert tpm["detail"].startswith(f"{COVERM}/votu_tpm.tsv (policy primary; each sample at most 1e6")
    [table_check] = [
        c for c in checks(run, "abundance_votus_and_samples") if c["module"] == "viral_abundance"
    ]
    assert table_check["state"] == "PASS" and table_check["detail"].startswith(f"{COVERM}/votu_tpm.tsv")


def test_acceptance_fails_coverm_tpm_above_1e6_and_a_zero_count_with_tpm(tmp_path):
    run = accepted_run(tmp_path, PRIMARY)
    coverm = run / COVERM
    table(coverm / "votu_tpm.tsv", ["vOTU", "S1", "S2"], [["v1", 500000, 7], ["v2", 600000, 600000]])
    table(coverm / "votu_counts_breadth_filtered.tsv", ["vOTU", "S1", "S2"], [["v1", 5, 0], ["v2", 12, 12]])
    [tpm] = checks(run, "tpm_sums_and_zero_counts")
    assert tpm["state"] == "FAIL"
    assert tpm["examples"] == [
        "S1: TPM sums to 1100000, expected 0 to 1e6 with no negative value",
        "v1 in S2: count 0 but TPM 7",
    ]


def test_acceptance_of_a_breadth_filtered_run_reads_the_unprefixed_matrices(tmp_path):
    run = acceptance_tests.fake_run(tmp_path)  # recorded with breadth_filtered
    # A CoverM matrix the run's consumers did not read: not checked.
    table(run / COVERM / "votu_tpm.tsv", ["vOTU", "S1", "S2"], [["v9", 5, 5]])
    [tpm] = checks(run, "tpm_sums_and_zero_counts")
    assert tpm["state"] == "PASS"
    assert tpm["detail"].startswith(
        f"{UNPREFIXED}/votu_tpm.tsv (policy breadth_filtered; each sample 1e6 or 0)"
    )
    # Below 1e6 is a failure for breadth_filtered, which renormalises.
    table(
        run / UNPREFIXED / "votu_tpm.tsv", ["votu", "S1", "S2"], [["v1", 400000, 0], ["v2", 500000, 1000000]]
    )
    [tpm] = checks(run, "tpm_sums_and_zero_counts")
    assert tpm["examples"] == ["S1: TPM sums to 900000, expected 1e6 or 0"]


def test_acceptance_skips_the_matrices_of_a_run_of_a_release_before_abundance_policies(tmp_path):
    run = accepted_run(tmp_path, PRE_POLICY)
    [tpm] = checks(run, "tpm_sums_and_zero_counts")
    assert tpm["state"] == "SKIP" and "bwa_coverm_primary_strict" in tpm["detail"]
    states = {
        c["state"] for c in checks(run, "abundance_votus_and_samples") if c["module"] == "viral_abundance"
    }
    assert states == {"SKIP"}


# ---------------------------------------------------------------- examples/mock15/compare.py


@pytest.mark.parametrize("split", [False, True], ids=["earlier_release", "per_policy_folders"])
@pytest.mark.parametrize("policy", ["primary", "breadth_filtered", "strict", None])
def test_mock15_checker_finds_the_tpm_where_the_workflow_resolver_puts_it(tmp_path, policy, split):
    run = tmp_path / "run"
    mock15_tests.record_policy(run, policy)
    if split:  # a run of B4-D5 on: the unprefixed status.json records the default-policy copies
        status = run / "results/viral_abundance/status.json"
        status.parent.mkdir(parents=True, exist_ok=True)
        status.write_text(json.dumps({"state": "succeeded", "default_policy": policy or "breadth_filtered"}))
    effective = json.loads(next((run / "provenance/attempts").glob("*/effective-config.json")).read_text())
    assert mock15.default_policy_tpm(run) == config.recorded_abundance(effective, run, "tpm")


def test_mock15_checker_refuses_a_run_of_a_release_before_abundance_policies(tmp_path):
    run = tmp_path / "run"
    mock15_tests.record_policy(run, "primary")
    config_path = next((run / "provenance/attempts").glob("*/effective-config.json"))
    effective = json.loads(config_path.read_text())
    effective["modules"]["viral_abundance"]["parameters"] = PRE_POLICY
    config_path.write_text(json.dumps(effective))
    with pytest.raises(mock15.InputError, match="bwa_coverm_primary_strict"):
        mock15.default_policy_tpm(run)


def test_mock15_scores_the_coverm_primary_tpm_of_a_default_run(tmp_path):
    data = mock15_tests.good_run()
    run, hits = mock15_tests.write_run(tmp_path, data)
    # A breadth_filtered matrix that ranks KUW1 first: never read for a primary run.
    table(run / UNPREFIXED / "votu_tpm.tsv", ["vOTU", mock15_tests.SAMPLE], [["v4", 1e6]])
    report = mock15.score(run, hits, mock15_tests.EXPECTED)
    assert (report["abundance_policy"], report["tpm_source"]) == ("primary", f"{COVERM}/votu_tpm.tsv")
    assert report["passed"], report["checks"]


def test_mock15_scores_the_unprefixed_tpm_of_a_breadth_filtered_run(tmp_path):
    run, hits = mock15_tests.write_run(tmp_path, mock15_tests.good_run(), policy="breadth_filtered")
    report = mock15.score(run, hits, mock15_tests.EXPECTED)
    assert report["tpm_source"] == f"{UNPREFIXED}/votu_tpm.tsv" and report["passed"]


def test_mock15_without_a_recorded_policy_is_an_input_error(tmp_path):
    run, hits = mock15_tests.write_run(tmp_path, mock15_tests.good_run())
    (run / "provenance/latest-attempt.json").unlink()
    assert mock15.main(["--run", str(run), "--hits", str(hits)]) == 2
