"""B4-D12 (the annotated MAG set setting) and the `mag_quality.tsv` export of B4-D16 (10), audit batch 4 M1.

The function tables and their denominators follow the set: tests/test_mag_function_sets.py. Here: the
setting is validated, the methods text names the set, and a catalog outside candidates mode delivers
``results/mag_catalog/mag_quality.tsv`` so ``export`` has a table to copy.
"""

import importlib.util
import os
import shutil
import subprocess
import sys
from pathlib import Path

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow/scripts"))
sys.path.insert(0, str(ROOT / "tests"))
from control import methods
from control.config import ConfigError, load_context
from control.export import SUPPLEMENTARY

SNAKEMAKE = shutil.which("snakemake")


def load_operations():
    sys.path.insert(0, str(ROOT / "workflow/scripts/mag"))
    spec = importlib.util.spec_from_file_location("mag_ops_m1", ROOT / "workflow/scripts/mag/operations.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def config_file(tmp_path, parameters):
    (tmp_path / "samples.tsv").write_text("sample\nS1\n")
    cfg = {
        "schema_version": 1,
        "project": {"id": "m1", "root": str(tmp_path)},
        "assay": "metagenome",
        "samples": "samples.tsv",
        "run": {"directory": "runs/one"},
        "modules": {"mag_annotation": {"enabled": True, "parameters": parameters}},
    }
    path = tmp_path / "config.yaml"
    path.write_text(yaml.safe_dump(cfg))
    return path


@pytest.mark.parametrize("value", ["hq_marker_candidate", "all_representatives"])
def test_annotated_set_accepts_the_two_sets(tmp_path, value):
    ctx = load_context(config_file(tmp_path, {"annotated_set": value, "quality_table": "q.tsv"}), ROOT)
    assert ctx.module("mag_annotation")["annotated_set"] == value


def test_annotated_set_default_is_the_marker_subset(tmp_path):
    ctx = load_context(config_file(tmp_path, {"quality_table": "q.tsv"}), ROOT)
    assert ctx.module("mag_annotation")["annotated_set"] == "hq_marker_candidate"


@pytest.mark.parametrize("value", ["all", "", None, True])
def test_unknown_annotated_set_is_refused_before_the_run(tmp_path, value):
    with pytest.raises(ConfigError, match="annotated_set") as error:
        load_context(config_file(tmp_path, {"annotated_set": value, "quality_table": "q.tsv"}), ROOT)
    assert error.value.code == "CFG006"


def test_methods_text_states_the_annotated_set():
    base = {"tools": {"eggnog": True, "kofam": False}, "databases": []}

    def n(name):
        return name

    hq = methods.mag_annotation({**base, "annotated_set": "hq_marker_candidate"}, n, None)
    every = methods.mag_annotation({**base, "annotated_set": "all_representatives"}, n, None)
    assert "labelled high quality by marker genes" in hq and "Other representatives were not annotated" in hq
    assert "every representative genome" in every and "not annotated" not in every


def test_representative_quality_keeps_only_the_catalogs_representatives(tmp_path):
    ops = load_operations()
    genomes = tmp_path / "genomes"
    genomes.mkdir()
    for name in ("b", "a"):
        (genomes / f"{name}.fa").write_text(">c\nACGT\n")
    quality = tmp_path / "quality.tsv"
    quality.write_text(
        "mag_id\tcompleteness\tcontamination\tselected\tcustom\n"
        "a\t95\t1\tTrue\tx\nb\t60\t8\tTrue\ty\nnot_a_representative\t99\t0\tTrue\tz\n"
    )
    out = tmp_path / "out/mag_quality.tsv"
    ops.representative_quality(genomes, quality, out)
    assert out.read_text().splitlines() == [
        "mag_id\tcompleteness\tcontamination\tselected\tcustom",
        "a\t95\t1\tTrue\tx",
        "b\t60\t8\tTrue\ty",
    ]
    quality.write_text("mag_id\tcompleteness\na\t95\n")
    with pytest.raises(ValueError, match="Missing quality evidence.*b"):
        ops.representative_quality(genomes, quality, out)


def test_export_copies_the_catalog_quality_table():
    assert "results/mag_catalog/mag_quality.tsv" in SUPPLEMENTARY


@pytest.mark.skipif(SNAKEMAKE is None, reason="Snakemake controller unavailable")
def test_catalog_with_external_genomes_plans_the_quality_table(tmp_path):
    import test_extensions_dag as dag

    cfg = dag.make_config(tmp_path, "mag_catalog", dag.CASES["mag_catalog"])
    result = subprocess.run(
        [
            SNAKEMAKE,
            "-s",
            str(ROOT / "workflow/Snakefile"),
            "--configfile",
            str(cfg),
            "--directory",
            str(tmp_path),
            "--runtime-source-cache-path",
            str(tmp_path / ".cache"),
            "--cores",
            "4",
            "--dry-run",
            "--rerun-triggers",
            "mtime",
        ],
        env=dict(os.environ, VIROME_INSPECT_FILE=str(tmp_path / "inspection.json")),
        capture_output=True,
        text=True,
        timeout=90,
    )
    assert result.returncode == 0, result.stdout + result.stderr
    assert "rule mag_representative_quality:" in result.stdout
    assert "results/mag_catalog/mag_quality.tsv" in result.stdout
