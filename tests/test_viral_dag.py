"""Native Snakemake selection tests; no tools or biological databases are executed."""

import json
from pathlib import Path
import shutil
import subprocess

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]


def run_dag(tmp_path, modules, *, reads=False, candidates=False):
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
        "defaults_contract": 2,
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
            "--dry-run",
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
        "rule viral_read_profiles",
        "rule annotation_viral_context",
        "rule predict_viral_genes",
    ]:
        assert expected in result.stdout


def test_quality_import_does_not_run_detection(tmp_path):
    result = run_dag(tmp_path, {"viral_quality": {"enabled": True}}, candidates=True)
    assert result.returncode == 0, result.stdout + result.stderr
    assert "rule assess_viral_quality" in result.stdout
    assert "rule viral_caller" not in result.stdout


def test_abundance_target_includes_mapping_policy_comparison(tmp_path):
    result = run_dag(tmp_path, {"viral_abundance": {"enabled": True}}, reads=True)
    assert result.returncode == 0, result.stdout + result.stderr
    assert "rule summarize_viral_abundance" in result.stdout
    assert "rule viral_mapping_sensitivity" in result.stdout
    assert "mapping_policy_sensitivity.tsv" in result.stdout
