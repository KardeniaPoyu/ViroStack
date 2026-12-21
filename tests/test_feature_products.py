"""Versioned feature contracts exercised by the ordinary workflow and reporting commands."""

import csv
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow/scripts"))
from lib.feature_products import FEATURE_TYPE, load_features, valid_cell
from control.status import code_digest
from planned_shell import execute
from test_local_module_release import assert_ok, cli, external_module, freeze


@pytest.mark.parametrize("value", ["90", "-1", "+2.5", ".5", "5.", "1e-5", "1.5E+3", "0", "", "NA"])
def test_number_cells_accept_plain_decimal_text(value):
    assert valid_cell(value, "number")


@pytest.mark.parametrize(
    "value",
    ["1_000", " 90 ", "90 ", " 90", "nan", "inf", "-Infinity", "1e999", "1,5", "0x10", "\u0661\u0662", "."],
)
def test_number_cells_reject_what_float_accepts_but_a_tsv_number_is_not(value):
    assert not valid_cell(value, "number")


def read_rows(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def file_hash(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def features(tmp_path, table_text="votu\tcopies\nv1\t0\n", state="completed"):
    catalog = tmp_path / "catalog.fna"
    catalog.write_text(">v1\nACGT\n>v2\nNNNN\n")
    path = tmp_path / "features.tsv"
    path.write_text(table_text)
    status = tmp_path / "status.json"
    status.write_text(
        json.dumps(
            {
                "output_schema_version": 1,
                "state": state,
                "catalog_sha256": file_hash(catalog),
                "table_sha256": file_hash(path),
            }
        )
    )
    spec = {
        "type": FEATURE_TYPE,
        "table": str(path),
        "status": str(status),
        "fields": {"copies": {"type": "integer", "unit": "records"}},
    }
    return catalog, {"import.lab": spec}


def test_feature_zero_and_missing_are_separate(tmp_path):
    catalog, spec = features(tmp_path)
    data, fields, sources = load_features(spec, catalog, {"v1", "v2"})
    assert data == {"v1": {"import__lab__copies": "0"}}
    assert fields == [
        {"source": "import.lab", "column": "import__lab__copies", "type": "integer", "unit": "records"}
    ]
    assert sources[0]["state"] == "completed" and sources[0]["origin"] == "imported"


@pytest.mark.parametrize(
    "content,state,expected",
    [
        ("votu\tcopies\nv1\tNaN\n", "completed", "invalid integer"),
        ("votu\tcopies\nv1\t0\nv1\t1\n", "completed", "duplicate"),
        ("votu\tcopies\nunknown\t2\n", "completed", "unknown"),
        ("votu\tcopies\nv1\t0\n", "empty_candidates", "disagrees with the catalog"),
        ("votu\tcopies\nv1\t0\n", "no_hits", "disagrees with table rows"),
    ],
)
def test_feature_contract_rejects_states_ids_and_types(tmp_path, content, state, expected):
    catalog, spec = features(tmp_path, content, state)
    with pytest.raises(ValueError, match=expected):
        load_features(spec, catalog, {"v1", "v2"})


def test_same_catalog_ids_do_not_override_sequence_identity(tmp_path):
    catalog, spec = features(tmp_path)
    catalog.write_text(catalog.read_text().replace("ACGT", "ACGA"))
    with pytest.raises(ValueError, match="does not match its status SHA-256"):
        load_features(spec, catalog, {"v1", "v2"})


@pytest.mark.skipif(shutil.which("snakemake") is None, reason="Snakemake controller unavailable")
def test_local_module_runs_through_normal_cli_and_joins_features(tmp_path):
    extension = external_module(tmp_path / "local", "catalog_stats")
    (extension / "references.bib").write_text("@misc{example_feature, title={Synthetic fixture reference}}\n")
    with (extension / "module.yaml").open("a") as manifest:
        manifest.write("citations: [example_feature]\n")
    release = freeze(tmp_path / "source-release", extension)
    project = tmp_path / "study"
    catalog = tmp_path / "catalog.fna"
    catalog.write_text(">v2\nNNNN\n>v1\nACGTNN\n")
    assert_ok(cli(release, "init", "--project", project))
    config = project / "configs/default/config.yaml"
    content = yaml.safe_load(config.read_text())
    content["inputs"] = {"viral_catalog": str(catalog)}
    content["modules"]["catalog_stats"]["enabled"] = True
    content["modules"]["result_summary"] = {
        "enabled": True,
        "parameters": {"feature_products": ["catalog_stats.composition"]},
    }
    config.write_text(yaml.safe_dump(content))
    assert_ok(cli(ROOT, "check", "--config", config))
    plan = cli(ROOT, "plan", "--config", config)
    assert_ok(plan)
    summary_job = plan.stdout.split("rule publish_typed_summary:", 1)[1].split("\n\n", 1)[0]
    assert (
        "catalog_stats/composition.tsv" in summary_job
        and '"explicit_products": ["catalog_stats.composition"]' in summary_job
    )
    execute(plan.stdout, "catalog_stats", project)
    execute(plan.stdout, "publish_abundance_projection", project)
    execute(plan.stdout, "publish_typed_summary", project)
    run = project / "runs/run-001"
    summary = run / "results/result_summary"
    annotated = read_rows(summary / "annotation.tsv")
    assert [row["votu"] for row in annotated] == ["v1", "v2"]
    assert [row["catalog_stats__composition__gc_fraction"] for row in annotated] == ["0.5", "NA"]
    assert read_rows(summary / "sources.tsv")[-1]["origin"] == "this_run"
    # The reporting command reads module metadata from an attempt's frozen source.
    provenance = run / "provenance"
    attempt = provenance / "attempts/a1"
    attempt.mkdir(parents=True)
    code = code_digest(json.loads((release / "release.json").read_text())["files"])
    (provenance / "run.json").write_text(
        json.dumps({"identity": "fixture", "scientific_identity": {"code": code}})
    )
    (provenance / "latest-attempt.json").write_text(json.dumps({"attempt": "a1"}))
    (attempt / "effective-config.json").write_text(
        json.dumps(
            {
                "modules": {"catalog_stats": {"enabled": True, "parameters": {}}},
            }
        )
    )
    (attempt / "record.json").write_text(json.dumps({"release": str(release)}))
    methods = tmp_path / "methods"
    assert_ok(cli(ROOT, "methods", "--run", run, "--output", methods))
    assert "Base composition was calculated" in (methods / "methods.md").read_text()
    assert "example_feature" in (methods / "references.bib").read_text()
    (provenance / "run.json").write_text(
        json.dumps({"identity": "fixture", "scientific_identity": {"code": "0" * 64}})
    )
    mismatch = cli(ROOT, "methods", "--run", run, "--output", tmp_path / "wrong-code")
    assert (
        mismatch.returncode != 0
        and "Frozen module declarations differ from the run's recorded code" in mismatch.stderr
    )


@pytest.mark.skipif(shutil.which("snakemake") is None, reason="Snakemake controller unavailable")
def test_workflow_accepts_same_contract_from_explicit_import(tmp_path):
    catalog, spec = features(tmp_path)
    manifest = tmp_path / "feature-import.json"
    manifest.write_text(json.dumps({"schema_version": 1, "name": "lab", "product": spec["import.lab"]}))
    config = tmp_path / "study.yaml"
    config.write_text(
        yaml.safe_dump(
            {
                "schema_version": 1,
                "assay": "metagenome",
                "project": {"root": str(tmp_path), "id": "study"},
                "inputs": {"viral_catalog": str(catalog)},
                "run": {"directory": "runs/one"},
                "modules": {
                    "result_summary": {"enabled": True, "parameters": {"feature_imports": [manifest.name]}}
                },
            }
        )
    )
    plan = cli(ROOT, "plan", "--config", config)
    assert_ok(plan)
    execute(plan.stdout, "publish_abundance_projection", tmp_path)
    execute(plan.stdout, "publish_typed_summary", tmp_path)
    summary = tmp_path / "runs/one/results/result_summary"
    annotated = read_rows(summary / "annotation.tsv")
    assert [row["import__lab__copies"] for row in annotated] == ["0", ""]
    assert read_rows(summary / "sources.tsv")[-1]["origin"] == "imported"


def test_upgrade_does_not_pin_a_package_whose_selected_product_disappeared(tmp_path):
    extension = external_module(tmp_path / "local", "catalog_stats")
    release = freeze(tmp_path / "first", extension)
    project = tmp_path / "study"
    assert_ok(cli(release, "init", "--project", project))
    catalog = tmp_path / "catalog.fna"
    catalog.write_text(">v1\nACGT\n")
    config = project / "configs/default/config.yaml"
    content = yaml.safe_load(config.read_text())
    content["inputs"] = {"viral_catalog": str(catalog)}
    content["modules"]["catalog_stats"]["enabled"] = True
    content["modules"]["result_summary"] = {
        "enabled": True,
        "parameters": {"feature_products": ["catalog_stats.composition"]},
    }
    config.write_text(yaml.safe_dump(content))
    old_lock = (project / "virostack.lock").read_bytes()
    manifest = extension / "module.yaml"
    manifest.write_text(manifest.read_text().replace("  composition:\n", "  renamed:\n"))
    changed = freeze(tmp_path / "second", extension)
    result = cli(ROOT, "upgrade", "--config", config, "--module-release", changed, "--accept")
    assert result.returncode != 0 and "product is not declared" in result.stderr
    assert (project / "virostack.lock").read_bytes() == old_lock
