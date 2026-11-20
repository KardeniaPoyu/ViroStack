"""Native Snakemake selection tests; no tools or biological databases are executed."""

import json
from pathlib import Path
import shutil
import subprocess

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]


def run_dag(tmp_path, modules, *, reads=False, candidates=False, mode="--dry-run", extra=()):
    (tmp_path / "samples.tsv").write_text(
        "sample\tread1\tread2\tcontigs\tviral_candidates\nS1\t"
        + ("r1.fq\tr2.fq" if reads else "\t")
        + "\tassembly.fna\t"
        + ("candidates.fna" if candidates else "")
        + "\n"
    )
    for name in ["assembly.fna", "catalog.fna", "candidates.fna"]:
        (tmp_path / name).write_text(">v1\nACGTACGT\n")
    for name in ["r1.fq", "r2.fq"]:
        (tmp_path / name).write_text("@read\nACGT\n+\nIIII\n")
    for name in ["anicalc.py", "aniclust.py", "dvf.py"]:
        (tmp_path / name).write_text("# structural fixture only\n")
    (tmp_path / "db").mkdir()
    (tmp_path / "databases.yaml").write_text(
        yaml.safe_dump(
            {
                name: {"path": "db", "version": "fixture-not-a-real-db"}
                for name in [
                    "vibrant",
                    "vibrant_models",
                    "virsorter2",
                    "dvf_models",
                    "checkv",
                    "genomad",
                    "phabox",
                    "dramv",
                    "eggnog",
                    "imgvr",
                ]
            }
        )
    )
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
    path = tmp_path / "config.yaml"
    path.write_text(yaml.safe_dump(config))
    command = shutil.which("snakemake")
    if not command:
        pytest.skip("Snakemake is not installed")
    result = subprocess.run(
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
            mode,
            *extra,
        ],
        capture_output=True,
        text=True,
    )
    return result


def test_selected_annotation_does_not_pull_unselected_modules(tmp_path):
    result = run_dag(
        tmp_path, {"viral_annotation": {"enabled": True, "parameters": {"tools": {"imgvr": True}}}}
    )
    assert result.returncode == 0, result.stdout + result.stderr
    assert "wildcards: tool=imgvr" in result.stdout
    for forbidden in [
        "rule assemble_reads",
        "rule viral_caller",
        "rule assess_viral_quality",
        "wildcards: tool=eggnog",
        "rule predict_viral_genes",
    ]:
        assert forbidden not in result.stdout


def test_core_dag_and_explicit_dram_context_parse(tmp_path):
    modules = {
        name: {"enabled": True}
        for name in [
            "qc",
            "assembly",
            "viral_detection",
            "viral_quality",
            "viral_catalog",
            "viral_abundance",
            "viral_annotation",
        ]
    }
    modules["viral_detection"]["parameters"] = {"tools": {"virsorter2": True}}
    modules["viral_catalog"]["parameters"] = {
        "anicalc_script": "anicalc.py",
        "aniclust_script": "aniclust.py",
    }
    modules["viral_annotation"]["parameters"] = {
        "tools": {"dramv": True, "eggnog": True},
        "dramv_context": True,
    }
    result = run_dag(tmp_path, modules, reads=True)
    assert result.returncode == 0, result.stdout + result.stderr
    for expected in [
        "rule qc_reads",
        "rule assemble_reads",
        "rule viral_caller",
        "rule assess_viral_quality",
        "rule build_viral_catalog",
        "rule viral_read_mapping",
        "rule annotation_viral_context",
        "rule predict_viral_genes",
    ]:
        assert expected in result.stdout


def test_quality_import_does_not_run_detection(tmp_path):
    result = run_dag(tmp_path, {"viral_quality": {"enabled": True}}, candidates=True)
    assert result.returncode == 0, result.stdout + result.stderr
    assert "rule assess_viral_quality" in result.stdout
    assert "rule viral_caller" not in result.stdout


def abundance_block(stdout, rule):
    return stdout.split(f"rule {rule}:")[1].split("\n\n")[0]


def test_default_abundance_computes_breadth_filtered_and_coverm_primary(tmp_path):
    result = run_dag(tmp_path, {"viral_abundance": {"enabled": True}}, reads=True)
    assert result.returncode == 0, result.stdout + result.stderr
    for rule in (
        "viral_read_mapping",
        "summarize_viral_abundance",
        "viral_coverm_profiles",
        "summarize_viral_coverm",
    ):
        assert f"rule {rule}:" in result.stdout
    assert "results/viral_abundance/coverm_primary/votu_tpm.tsv" in result.stdout
    for absent in ("viral_mapping_sensitivity", "coverm_strict"):
        assert absent not in result.stdout
    block = abundance_block(result.stdout, "summarize_viral_abundance")
    assert "votu_tpm.tsv" in block and "votu_reference_breadth_percent.tsv" in block
    assert "votu_read_filtered_counts" not in result.stdout


def test_breadth_filtered_default_runs_without_coverm(tmp_path):
    params = {"default_policy": "breadth_filtered", "coverm_policies": []}
    result = run_dag(tmp_path, {"viral_abundance": {"enabled": True, "parameters": params}}, reads=True)
    assert result.returncode == 0, result.stdout + result.stderr
    for rule in ("viral_read_mapping", "summarize_viral_abundance"):
        assert f"rule {rule}:" in result.stdout
    for absent in ("viral_coverm_profiles", "summarize_viral_coverm", "viral_mapping_sensitivity", "coverm"):
        assert absent not in result.stdout
    block = abundance_block(result.stdout, "summarize_viral_abundance")
    assert "votu_tpm.tsv" in block and "votu_reference_breadth_percent.tsv" in block
    assert "votu_read_filtered_counts" not in result.stdout


def test_optional_coverm_policies_are_added_beside_the_default(tmp_path):
    params = {"coverm_policies": ["primary", "strict"]}
    result = run_dag(tmp_path, {"viral_abundance": {"enabled": True, "parameters": params}}, reads=True)
    assert result.returncode == 0, result.stdout + result.stderr
    for rule in ("viral_coverm_profiles", "summarize_viral_coverm", "viral_mapping_sensitivity"):
        assert f"rule {rule}:" in result.stdout
    assert "results/viral_abundance/coverm_strict/votu_tpm.tsv" in result.stdout
    assert "results/viral_abundance/coverm_primary/votu_tpm.tsv" in result.stdout
    assert "mapping_policy_sensitivity.tsv" in result.stdout
    assert "rule summarize_viral_abundance:" in result.stdout


def test_default_policy_must_be_computed(tmp_path):
    params = {"default_policy": "strict"}
    result = run_dag(tmp_path, {"viral_abundance": {"enabled": True, "parameters": params}}, reads=True)
    assert result.returncode != 0 and "not computed" in result.stdout + result.stderr


def test_result_summary_reads_the_default_matrices_and_follows_default_policy(tmp_path):
    modules = {"viral_abundance": {"enabled": True}, "result_summary": {"enabled": True}}
    result = run_dag(tmp_path, modules, reads=True)
    assert result.returncode == 0, result.stdout + result.stderr
    block = abundance_block(result.stdout, "publish_typed_summary")
    for name in ("votu_counts_breadth_filtered", "votu_tpm", "votu_rpkm", "votu_mean_depth"):
        assert f"results/viral_abundance/coverm_primary/{name}.tsv" in block
    params = {"default_policy": "strict", "coverm_policies": ["strict"]}
    modules["viral_abundance"] = {"enabled": True, "parameters": params}
    result = (
        run_dag(tmp_path / "second", modules, reads=True) if (tmp_path / "second").mkdir() is None else None
    )
    assert result.returncode == 0, result.stdout + result.stderr
    assert "results/viral_abundance/coverm_strict/votu_tpm.tsv" in abundance_block(
        result.stdout, "publish_typed_summary"
    )
