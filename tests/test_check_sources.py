"""`check` reports external-source problems (SNP001/SNP002) that run and prepare would refuse later."""

import os
import shutil
import subprocess
import sys
from pathlib import Path

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]
pytestmark = pytest.mark.skipif(shutil.which("snakemake") is None, reason="Snakemake controller unavailable")


def project(tmp_path, with_symlink):
    tools = tmp_path / "tools"
    tools.mkdir()
    for name in ("anicalc.py", "aniclust.py"):
        (tools / name).write_text("# structural fixture only\n")
    if with_symlink:
        os.symlink(tools / "anicalc.py", tools / "link.py")
    (tmp_path / "candidates.fna").write_text(">v1\nACGTACGT\n")
    (tmp_path / "samples.tsv").write_text(
        "sample\tread1\tread2\tcontigs\tviral_candidates\nS1\t\t\t\tcandidates.fna\n"
    )
    config = {
        "schema_version": 1,
        "project": {"id": "fixture", "root": str(tmp_path)},
        "assay": "metagenome",
        "samples": "samples.tsv",
        "run": {"directory": "runs/a"},
        "modules": {
            "viral_catalog": {
                "enabled": True,
                "parameters": {
                    "anicalc_script": str(tools / "anicalc.py"),
                    "aniclust_script": str(tools / "aniclust.py"),
                },
            }
        },
    }
    path = tmp_path / "config.yaml"
    path.write_text(yaml.safe_dump(config))
    return path


def check(config):
    return subprocess.run(
        [sys.executable, str(ROOT / "scripts/pipeline.py"), "check", "--config", str(config)],
        capture_output=True,
        text=True,
    )


def test_symlink_in_source_folder_fails_check(tmp_path):
    result = check(project(tmp_path, with_symlink=True))
    assert result.returncode == 2 and "SNP002" in result.stderr and "symlink" in result.stderr


def test_dedicated_source_folder_passes_this_part_of_check(tmp_path):
    result = check(project(tmp_path, with_symlink=False))
    assert "SNP00" not in result.stderr
