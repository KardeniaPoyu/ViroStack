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


def tables(run, tpm, alpha):
    (run / "results/viral_abundance").mkdir(parents=True)
    (run / "results/viral_diversity").mkdir(parents=True)
    (run / "results/viral_abundance/votu_tpm.tsv").write_text(
        "vOTU\tS1\tS2\n" + "".join(f"{name}\t{a}\t{b}\n" for name, (a, b) in tpm.items())
    )
    (run / "results/viral_diversity/alpha.tsv").write_text("sample\tshannon\nS1\t" + alpha + "\n")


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
