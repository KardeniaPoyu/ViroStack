"""Saved functional input bindings, with arbitrary inert fixture labels."""

import json
import runpy
import shutil
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow/scripts"))

from control.module_hooks import load_hooks  # noqa: E402
from control.product_bindings import Product  # noqa: E402
from lib.content_hash import file_sha256  # noqa: E402
from lib.states import write_status  # noqa: E402

CHECKS = ROOT / "modules/functional_summary/scripts/input_checks.py"
BINDS = load_hooks(CHECKS)


def put(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(data)
    return path


def write_saved_functional_inputs(tmp_path):
    saved = tmp_path / "saved"
    table = put(
        saved / "genes.tsv",
        "votu\tgene_id\tstart\tend\tstrand\tko_ids\tsource\tflags\n"
        "marker-a\tlabel-a\tNA\tNA\tNA\tNA\tfixture-label\tNA\n",
    )
    artifact = put(saved / "retained.tsv", "scaffold\tgene_position\nmarker-a\tlabel-a\n")
    receipt = saved / "genes.status.json"
    write_status(
        receipt,
        "completed",
        origin="imported",
        table_sha256=file_sha256(table),
        retained_artifacts={"mge_annotations": {"path": artifact.name, "sha256": file_sha256(artifact)}},
    )
    gene = {
        "files": {"table": str(table), "status": str(receipt)},
        "role": "mge_annotations",
        "artifact": str(artifact),
        "sha256": file_sha256(artifact),
    }
    matrices = {
        name: put(saved / f"{name}.tsv", "vOTU\tsB\tsA\nmarker-a\t0.00000\t3.00000\n")
        for name in ("counts", "tpm", "rpkm", "mean_depth")
    }
    manifest = put(
        saved / "measurements.json",
        json.dumps(
            {
                "metadata": {
                    "policy": "fixture",
                    "sample_ids": ["sB", "sA"],
                    "file_sha256": {name: file_sha256(path) for name, path in matrices.items()},
                },
                "files": {name: path.name for name, path in matrices.items()},
            }
        ),
    )
    return {
        "gene": gene,
        "abundance": {"manifest": str(manifest), **{name: str(path) for name, path in matrices.items()}},
    }


@pytest.fixture
def saved_inputs(tmp_path):
    return write_saved_functional_inputs(tmp_path)


def test_verified_artifacts_and_bundle_report_exact_hashes(tmp_path, saved_inputs):
    marker = tmp_path / "marker.json"
    BINDS.verify_inputs(saved_inputs, marker)
    record = json.loads(marker.read_text())
    assert record["gene_annotations"]["artifact_sha256"] == saved_inputs["gene"]["sha256"]
    assert record["abundance_set_sha256"] == file_sha256(Path(saved_inputs["abundance"]["manifest"]))


@pytest.mark.parametrize(
    ("changed", "message"),
    [
        ("table", "gene table digest"),
        ("artifact", "retained artifact digest"),
        ("member", "bundle file digest"),
        ("substitution", "bound files differ"),
    ],
)
def test_binding_failure_prevents_validation_marker(tmp_path, saved_inputs, changed, message):
    gene, abundance = saved_inputs["gene"], saved_inputs["abundance"]
    if changed == "table":
        Path(gene["files"]["table"]).write_text("edited")
    elif changed == "artifact":
        Path(gene["artifact"]).write_text("edited")
    elif changed == "member":
        Path(abundance["counts"]).write_text("edited")
    else:
        abundance["counts"] = abundance["tpm"]
    marker = tmp_path / "marker.json"
    with pytest.raises(ValueError, match=message):
        BINDS.verify_inputs(saved_inputs, marker)
    assert not marker.exists()


def test_retained_artifact_cannot_escape_receipt_location(tmp_path, saved_inputs):
    receipt = Path(saved_inputs["gene"]["files"]["status"])
    record = json.loads(receipt.read_text())
    record["retained_artifacts"]["mge_annotations"]["path"] = "../different.tsv"
    receipt.write_text(json.dumps(record))
    with pytest.raises(ValueError):
        BINDS.retained_reference(receipt, "mge_annotations")


def write_saved_functional_config(tmp_path, saved_inputs):
    samples = "sample\tread1\tread2\nsB\tsB-1.fq\tsB-2.fq\nsA\tsA-1.fq\tsA-2.fq\n"
    put(tmp_path / "samples.tsv", samples)
    for sample in ("sB", "sA"):
        for mate in (1, 2):
            put(tmp_path / f"{sample}-{mate}.fq", "@toy\nACGT\n+\nIIII\n")
    config = put(
        tmp_path / "config.yaml",
        yaml.safe_dump(
            {
                "schema_version": 1,
                "project": {"id": "fixture", "root": str(tmp_path)},
                "assay": "metagenome",
                "samples": "samples.tsv",
                "run": {"directory": "run"},
                "inputs": {
                    "products": {
                        "labels": {"type": "gene_annotations@1", "files": saved_inputs["gene"]["files"]},
                        "measures": {
                            "type": "abundance_set@1",
                            "files": {"manifest": saved_inputs["abundance"]["manifest"]},
                        },
                    },
                },
                "modules": {
                    "functional_summary": {"enabled": True, "parameters": {"mge": {"enabled": True}}},
                },
            }
        ),
    )
    return config


@pytest.mark.skipif(not shutil.which("snakemake"), reason="Snakemake unavailable")
def test_functional_mge_dag_uses_saved_inputs_and_verification(tmp_path, saved_inputs):
    config = write_saved_functional_config(tmp_path, saved_inputs)
    plan = subprocess.run(
        [
            "snakemake",
            "--snakefile",
            str(ROOT / "workflow/Snakefile"),
            "--configfile",
            str(config),
            "--directory",
            str(tmp_path / "run"),
            "--runtime-source-cache-path",
            str(tmp_path / "cache"),
            "--cores",
            "1",
            "--dry-run",
            "--printshellcmds",
        ],
        capture_output=True,
        text=True,
    )
    assert plan.returncode == 0, plan.stdout + plan.stderr
    summary_job = plan.stdout.split("rule evidence_mge:", 1)[1].split("\n\n", 1)[0]
    assert saved_inputs["gene"]["artifact"] in summary_job
    assert saved_inputs["abundance"]["tpm"] in summary_job
    assert "validated/mge.json" in summary_job
    validation_job = plan.stdout.split("rule functional_summary_validate_inputs:", 1)[1].split("\n\n", 1)[0]
    assert all(path in validation_job for path in saved_inputs["abundance"].values())
    assert all(path in validation_job for path in saved_inputs["gene"]["files"].values())
    assert "rule all" in plan.stdout

    run = tmp_path / "run"
    (run / "logs/functional_summary/shared").mkdir(parents=True, exist_ok=True)
    for script in ("input_checks.py", "build_mge_evidence.py"):
        commands = [
            line.removeprefix("Shell command: ")
            for line in plan.stdout.splitlines()
            if line.startswith("Shell command: ") and script in line
        ]
        assert len(commands) == 1
        subprocess.run(["bash", "-c", commands[0]], cwd=run, check=True)
    reference = tmp_path / "historical"
    subprocess.run(
        [
            sys.executable,
            str(ROOT / "workflow/scripts/evidence/build_mge_evidence.py"),
            "--annotation",
            saved_inputs["gene"]["artifact"],
            "--abundance",
            saved_inputs["abundance"]["tpm"],
            "--outdir",
            str(reference),
        ],
        check=True,
    )
    observed = run / "results/functional_summary/mge"
    actual_tables = {path.name: path.read_bytes() for path in observed.glob("*.tsv")}
    expected_tables = {path.name: path.read_bytes() for path in reference.glob("*.tsv")}
    assert len(expected_tables) == 4 and actual_tables == expected_tables


def test_imported_abundance_binding_does_not_lookup_retired_producer(saved_inputs):
    files = saved_inputs["abundance"]
    product = Product("import.saved", "abundance_set@1", "imported", {"manifest": files["manifest"]})
    context = SimpleNamespace(
        repo=ROOT,
        products=lambda kind: [product],
        product=lambda kind, name: product,
        data_path=lambda path: path,
    )
    hooks = load_hooks(ROOT / "modules/functional_summary/hooks.py")
    assert hooks.functional_abundance_inputs(context) == files


def write_native_functional_gene_config(root):
    api = runpy.run_path(str(ROOT / "scripts/plan_fingerprint.py"))
    modules = {
        "viral_annotation": {"enabled": True, "parameters": {"tools": {"dramv": True}}},
        "functional_summary": {
            "enabled": True,
            "parameters": {"mge": {"enabled": True, "abundance": "table.tsv"}},
        },
    }
    return api["make_project"](root, modules)


@pytest.mark.skipif(not shutil.which("snakemake"), reason="Snakemake unavailable")
def test_functional_summary_uses_native_gene_receipt(tmp_path):
    config = write_native_functional_gene_config(tmp_path)
    result = subprocess.run(
        [sys.executable, str(ROOT / "scripts/pipeline.py"), "plan", "--config", str(config), "--cores", "1"],
        capture_output=True,
        text=True,
    )
    assert result.returncode == 0, result.stdout + result.stderr
    assert "rule publish_retained_gene_annotations:" in result.stdout
    check = result.stdout.split("rule functional_summary_validate_inputs:", 1)[1].split("\n\n", 1)[0]
    assert "dramv/genes.tsv" in check and "dramv/genes.status.json" in check
    assert "dramv/annotations.tsv" in check
    report = result.stdout.split("rule evidence_mge:", 1)[1].split("\n\n", 1)[0]
    assert "dramv/annotations.tsv" in report and "validated/mge.json" in report


def test_native_gene_projection_uses_recorded_ids_and_retains_legacy_bytes(tmp_path):
    catalog = put(tmp_path / "catalog.fna", ">v1\nACGTACGT\n")
    source = put(
        tmp_path / "annotations.tsv",
        "\tscaffold\tamg_flags\tstart_position\tend_position\norf-1\tv1\tmarker\t2.0\t4\n",
    )
    assessment = tmp_path / "assessment.json"
    write_status(assessment, "completed", origin="this_run")
    table, status = tmp_path / "genes.tsv", tmp_path / "genes.status.json"
    program = ROOT / "modules/viral_annotation/scripts/publish_gene_annotations.py"
    command = [
        sys.executable,
        str(program),
        "--catalog",
        str(catalog),
        "--source",
        str(source),
        "--assessment",
        str(assessment),
        "--table",
        str(table),
        "--status",
        str(status),
    ]
    previous = source.read_bytes()
    subprocess.run([*command, "--native"], check=True)
    assert source.read_bytes() == previous
    assert table.read_text().splitlines()[1].split("\t")[:4] == ["v1", "orf-1", "2", "4"]
    binding = {
        "gene": {
            "files": {"table": str(table), "status": str(status)},
            "role": "mge_annotations",
            "artifact": str(source),
            "origin": "this_run",
        },
        "abundance": None,
    }
    BINDS.verify_inputs(binding, tmp_path / "verified.json")
    source.write_text("scaffold\tamg_flags\nv1\tmarker\n")
    rejected = subprocess.run([*command, "--native"], capture_output=True, text=True)
    assert rejected.returncode != 0 and "no recorded gene identifier" in rejected.stderr
    subprocess.run(command, check=True)
    assert json.loads(status.read_text())["state"] == "unavailable"

    source.write_text("scaffold\tamg_flags\n")
    write_status(assessment, "empty_candidates", origin="this_run")
    mismatch = subprocess.run([*command, "--native"], capture_output=True, text=True)
    assert mismatch.returncode != 0 and "candidate state differs" in mismatch.stderr
    catalog.write_text("")
    subprocess.run([*command, "--native"], check=True)
    assert json.loads(status.read_text())["state"] == "empty_candidates"
    BINDS.verify_inputs(binding, tmp_path / "verified-empty.json")


@pytest.mark.skipif(not shutil.which("snakemake"), reason="Snakemake unavailable")
def test_kegg_requests_annotation_without_legacy_summary_reports(tmp_path):
    api = runpy.run_path(str(ROOT / "scripts/plan_fingerprint.py"))
    config = api["make_project"](tmp_path, api["scenarios"]()["recipe/catalog-to-virome-ecology"])
    settings = yaml.safe_load(config.read_text())
    settings["modules"]["result_summary"] = {"enabled": False}
    settings["modules"]["functional_summary"] = {"enabled": True, "parameters": {"kegg": {"enabled": True}}}
    settings["modules"]["viral_abundance"].setdefault("parameters", {}).update(
        coverm_policies=["primary", "strict"], default_policy="strict"
    )
    databases = tmp_path / "databases.yaml"
    entries = yaml.safe_load(databases.read_text())
    entries["kegg_mapping"] = {"path": "db", "version": "fixture"}
    databases.write_text(yaml.safe_dump(entries))
    for layer in ("pathway", "module", "brite"):
        put(tmp_path / "db" / f"ko_to_{layer}.tsv", "ko\tcategory\n")
        put(tmp_path / "db" / f"{layer}_list.tsv", "category\tlabel\n")
    config.write_text(yaml.safe_dump(settings))
    result = subprocess.run(
        [sys.executable, str(ROOT / "scripts/pipeline.py"), "plan", "--config", str(config), "--cores", "1"],
        capture_output=True,
        text=True,
    )
    assert result.returncode == 0, result.stdout + result.stderr
    assert "rule evidence_kegg:" in result.stdout
    assert "--annotation-only" in result.stdout
    assert "rule publish_summary_legacy_reports:" not in result.stdout
    kegg = result.stdout.split("rule evidence_kegg:", 1)[1].split("\n\n", 1)[0]
    assert "results/result_summary/annotation.tsv" in kegg
    assert "report_handoff.json" not in kegg and "result_summary/status.json" not in kegg
    abundance = result.stdout.split("rule evidence_kegg_abundance_adapter:", 1)[1].split("\n\n", 1)[0]
    assert "coverm_strict/votu_tpm.tsv" in abundance
    assert "coverm_strict/votu_counts_breadth_filtered.tsv" in abundance
