"""Native Snakemake structural checks; these do not execute biological tools."""

import json
import os
from pathlib import Path
import shutil
import subprocess
import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]
SNAKEMAKE = shutil.which("snakemake")
pytestmark = pytest.mark.skipif(SNAKEMAKE is None, reason="Snakemake controller unavailable")
CASES = {
    "mag_binning": {},
    "mag_quality": {},
    "mag_catalog": {"genomes": "mags", "quality_table": "quality.tsv"},
    "mag_abundance": {},
    "mag_annotation": {"quality_table": "quality.tsv"},
    "functional_annotation": {"diamond_databases": ["custom"], "hmm_profiles": ["hmm"]},
    "microbial_profiles": {
        "tools": {"kraken2": True, "metaphlan": True, "humann": True},
        "metaphlan_index": "fixture",
    },
    "crispr": {},
    "defense": {},
    "microdiversity": {},
    "host_prediction": {},
}


def make_config(tmp_path, module, parameters):
    (tmp_path / "samples.tsv").write_text(
        "sample\tread1\tread2\tcontigs\ns\treads_1.fq\treads_2.fq\tcontigs.fa\n"
    )
    for mate in (1, 2):
        (tmp_path / f"reads_{mate}.fq").write_text("@r\nACGT\n+\nIIII\n")
    for name, data in [
        ("contigs.fa", ">c\nACGT\n"),
        ("viruses.fa", ">v\nACGT\n"),
        ("proteins.faa", ">v_1\nMAA\n"),
    ]:
        (tmp_path / name).write_text(data)
    (tmp_path / "mags").mkdir()
    (tmp_path / "mags/g.fa").write_text(">c\nACGT\n")
    (tmp_path / "quality.tsv").write_text(
        "mag_id\tcompleteness\tcontamination\tselected\thq_marker_candidate\tgenome_sha256\n"
    )
    db = {}
    for name in [
        "checkm2",
        "gunc",
        "gtdb",
        "eggnog",
        "kofam_profiles",
        "kofam_ko_list",
        "iphop",
        "kraken2",
        "metaphlan",
        "humann_nucleotide",
        "humann_protein",
        "defensefinder",
        "custom",
        "hmm",
    ]:
        (tmp_path / name).mkdir()
        db[name] = {"path": name, "version": "fixture"}
    (tmp_path / "databases.yaml").write_text(yaml.safe_dump(db))
    cfg = {
        "schema_version": 1,
        "defaults_contract": 3,
        "project": {"id": "fixture", "root": str(tmp_path)},
        "assay": "metagenome",
        "samples": "samples.tsv",
        "run": {"directory": "runs/one"},
        "databases": "databases.yaml",
        "inputs": {"viral_catalog": "viruses.fa", "proteins": "proteins.faa", "mags": "mags"},
        "modules": {module: {"enabled": True, "parameters": parameters}},
    }
    path = tmp_path / "config.yaml"
    path.write_text(yaml.safe_dump(cfg))
    return path


@pytest.mark.parametrize("module,parameters", CASES.items())
def test_independent_module_native_dryrun(tmp_path, module, parameters):
    cfg = make_config(tmp_path, module, parameters)
    inspect = tmp_path / "inspection.json"
    cmd = [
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
    ]
    result = subprocess.run(
        cmd,
        env=dict(os.environ, VIROME_INSPECT_FILE=str(inspect)),
        capture_output=True,
        text=True,
        timeout=90,
    )
    assert result.returncode == 0, result.stdout + result.stderr
    metadata = json.loads(inspect.read_text())
    assert metadata["modules"] == [module]
    if module.startswith("mag_"):
        assert "rule host_prediction:" not in result.stdout
        assert "rule viral_detection" not in result.stdout
        assert all(item["name"] != "iphop" for item in metadata["requirements"])
    if module == "crispr":
        assert "rule mag_" not in result.stdout
        assert all(item["kind"] != "database" for item in metadata["requirements"])
