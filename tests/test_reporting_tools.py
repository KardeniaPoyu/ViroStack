"""`claims`, `sensitivity`, `compare` and `crate`: reporting tools that read records and never change a run."""

import importlib.util
import json
import sys
from pathlib import Path

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow/scripts"))
sys.path.insert(0, str(ROOT / "scripts"))
import pipeline  # noqa: E402
from control.claims import check_text, load_claims  # noqa: E402
from control.config import ConfigError  # noqa: E402
from control.crate import build_crate  # noqa: E402
from control.sensitivity import compare_runs, spearman, vary  # noqa: E402


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


pf = load("plan_fingerprint_for_reporting", ROOT / "scripts/plan_fingerprint.py")
methods_tests = load("methods_fixture_for_reporting", ROOT / "tests/test_methods.py")


def test_claims_flag_overreaching_wording_and_unknown_citations(tmp_path, capsys):
    claims = load_claims(ROOT)
    text = "vOTU v1 had the highest particle counts [claim:abundance.dna_reads].\nSee [claim:nope].\nPlain line.\n"
    findings = check_text(text, claims)
    assert [(item.line, item.claim) for item in findings] == [(1, "abundance.dna_reads"), (2, "nope")]
    assert check_text("Reads mapped to v1 made up 5% of the library.", claims) == []
    draft = tmp_path / "draft.md"
    draft.write_text(text)
    assert pipeline.main(["claims", "--text", str(draft)]) == 1
    assert "CLAIM [abundance.dna_reads]" in capsys.readouterr().out


def test_sensitivity_variant_changes_one_setting_and_validates_it(tmp_path):
    modules = {"viral_catalog": {"enabled": True, "parameters": pf.ALONE_PARAMETERS["viral_catalog"]}}
    config = pf.make_project(tmp_path / "p", modules)
    variant = vary(config, "viral_catalog.ani_percent", "90", "runs/ani90", "ani90", ROOT)
    data = yaml.safe_load(variant.read_text())
    assert data["modules"]["viral_catalog"]["parameters"]["ani_percent"] == 90
    assert data["run"]["directory"] == "runs/ani90" and variant.parent == config.parent
    with pytest.raises(ConfigError) as caught:
        vary(config, "viral_catalog.not_a_key", "1", "runs/x", "bad", ROOT)
    assert caught.value.code == "CFG005" and not config.with_name("config.bad.yaml").exists()


SEQUENCES = {"v1": "ACGTAAAA", "v2": "CCCCGGGG", "v3": "TTTTACGT", "v4": "GGGGTTTT"}


def tables(run, tpm, alpha):
    record_breadth_filtered(run)
    (run / "results/viral_abundance").mkdir(parents=True)
    (run / "results/viral_diversity").mkdir(parents=True)
    (run / "results/viral_catalog").mkdir(parents=True)
    (run / "results/viral_catalog/representatives.fna").write_text(
        "".join(f">{name}\n{SEQUENCES[name]}\n" for name in tpm)
    )
    (run / "results/viral_abundance/votu_tpm.tsv").write_text(
        "vOTU\tS1\tS2\n" + "".join(f"{name}\t{a}\t{b}\n" for name, (a, b) in tpm.items())
    )
    (run / "results/viral_abundance/sample_mapping_summary.tsv").write_text(
        "sample_id\tretained_votu\nS1\t1\nS2\t1\n"
    )
    (run / "results/viral_diversity/alpha.tsv").write_text("sample\tshannon\nS1\t" + alpha + "\n")
    (run / "results/viral_diversity/status.json").write_text(
        json.dumps({"state": "completed", "policy": "explicit"})
    )


def record_breadth_filtered(run):
    """The latest attempt's effective configuration: viral_abundance with breadth_filtered as default."""
    attempt = run / "provenance/attempts/a1"
    attempt.mkdir(parents=True)
    (attempt / "record.json").write_text(json.dumps({"attempt": "a1", "state": "succeeded", "started": "t"}))
    parameters = {"default_policy": "breadth_filtered", "coverm_policies": []}
    modules = {
        "viral_abundance": {"enabled": True, "parameters": parameters},
        "viral_catalog": {"enabled": True, "parameters": {}},
        "viral_diversity": {"enabled": True, "parameters": {"policy": "default"}},
    }
    (attempt / "effective-config.json").write_text(json.dumps({"modules": modules}))


def test_compare_reports_overlap_and_rank_agreement(tmp_path):
    a, b = tmp_path / "a", tmp_path / "b"
    tables(a, {"v1": (10, 20), "v2": (5, 5), "v3": (1, 0), "v4": (0, 1)}, "2.0")
    tables(b, {"v1": (12, 18), "v2": (4, 6), "v3": (2, 0)}, "1.5")
    result = compare_runs(a, b)
    assert result["votus"] == [4, 3] and result["shared_votus"] == 3
    assert result["mean_tpm_spearman_shared"] == 1.0 and result["mean_shannon"] == [2.0, 1.5]
    assert spearman([1, 2], [2, 1]) is None


def test_crate_describes_workflow_attempts_products_and_databases(tmp_path):
    run = methods_tests.fake_run(tmp_path, enable_all=False)
    product = run / "results/qc/S1/fastp.json"
    product.parent.mkdir(parents=True)
    product.write_text("{}")
    (run / "provenance/products.json").write_text(
        json.dumps({"files": {"results/qc/S1/fastp.json": {"sha256": "a" * 64}}})
    )
    crate = build_crate(run, tmp_path / "crate")
    ids = [item["@id"] for item in crate["@graph"]]
    assert len(ids) == len(set(ids)) and "./" in ids and "#database/checkv" in ids
    files = [
        item
        for item in crate["@graph"]
        if item.get("@type") == "File" and item["name"].startswith("results/")
    ]
    assert files and all((tmp_path / "crate" / item["@id"]).resolve() == product.resolve() for item in files)
    assert pipeline.main(["crate", "--run", str(run)]) == 0
    assert (run.parent.parent / "crate" / run.name / "ro-crate-metadata.json").is_file()


def crate_of_a_recorded_run(tmp_path, licence=None):
    run = methods_tests.fake_run(tmp_path, enable_all=False)
    product = run / "results/qc/S1/fastp.json"
    product.parent.mkdir(parents=True)
    product.write_text("{}")
    (run / "provenance/products.json").write_text(
        json.dumps({"files": {"results/qc/S1/fastp.json": {"sha256": "a" * 64}}})
    )
    record = run / "provenance/attempts/a1/record.json"
    data = json.loads(record.read_text())
    data.update(release=str(ROOT), started="2026-11-18T01:00:00+00:00", state="succeeded")
    record.write_text(json.dumps(data))
    out = run.parent.parent / "crate" / run.name
    arguments = ["crate", "--run", str(run), *(["--license", licence] if licence else [])]
    assert pipeline.main(arguments) == 0
    return out, json.loads((out / "ro-crate-metadata.json").read_text())


def test_crate_meets_the_requirements_the_official_validator_reported(tmp_path):
    # rocrate-validator refused the first crates: terms outside the context, a root without
    # description, licence and date, and a main workflow that was no file of the crate.
    out, crate = crate_of_a_recorded_run(tmp_path, licence="https://creativecommons.org/licenses/by/4.0/")
    graph = {item["@id"]: item for item in crate["@graph"]}
    root = graph["./"]
    assert root["license"] == "https://creativecommons.org/licenses/by/4.0/"
    assert root["description"] and root["datePublished"] == "2026-11-18T01:00:00+00:00"
    assert {item["@id"] for item in root["conformsTo"]} == {
        "https://w3id.org/ro/wfrun/process/0.5",
        "https://w3id.org/ro/wfrun/workflow/0.5",
        "https://w3id.org/workflowhub/workflow-ro-crate/1.0",
    }
    workflow = graph[root["mainEntity"]["@id"]]
    assert "File" in workflow["@type"] and (out / workflow["@id"]).resolve() == ROOT / "workflow/Snakefile"
    assert {"@id": workflow["@id"]} in root["hasPart"]
    terms = {"sha256"}  # defined by the crate's own context
    assert terms == set(crate["@context"][1])
    assert not any("environment" in item for item in crate["@graph"])
    assert graph["#attempt/a1"]["actionStatus"] == {"@id": "http://schema.org/CompletedActionStatus"}


def test_crate_without_a_stated_licence_says_so(tmp_path):
    _, crate = crate_of_a_recorded_run(tmp_path)
    root = next(item for item in crate["@graph"] if item["@id"] == "./")
    assert root["license"].startswith("Not stated")


def test_crate_passes_the_official_validator_when_it_is_installed(tmp_path):
    import shutil
    import subprocess

    validator = shutil.which("rocrate-validator")
    if not validator:
        pytest.skip("rocrate-validator is not installed (pip install roc-validator)")
    out, _ = crate_of_a_recorded_run(tmp_path)
    for profile in ("ro-crate-1.1", "workflow-run-crate-0.5"):
        report = tmp_path / f"{profile}.json"
        subprocess.run(
            [validator, "-y", "validate", "-p", profile, "-l", "required", "--no-paging"]
            + ["-f", "json", "-o", str(report), str(out)],
            capture_output=True,
            text=True,
        )
        result = json.loads(report.read_text())
        assert result["passed"], [issue["message"] for issue in result["issues"]]
