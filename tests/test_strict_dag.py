"""Snakemake's strict DAG evaluation passes with every module enabled.

Without the sample wildcard constraint in workflow/Snakefile, `{sample}` also matched names such as
`metaphlan/summary/merged_abundance_table` and `crispr/shared/status.json`; Snakemake tolerates that
by default and fails under `--strict-dag-evaluation`.
"""

import os
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT / "workflow/scripts"))
import plan_fingerprint  # noqa: E402

SNAKEMAKE = shutil.which("snakemake")
pytestmark = pytest.mark.skipif(SNAKEMAKE is None, reason="Snakemake controller unavailable")


def test_strict_dag_evaluation_with_every_module(tmp_path):
    # The ambiguity needs a per-sample rule and a merged file in the same directory, so the scenario
    # with every module enabled is the one that showed it.
    config = plan_fingerprint.make_project(tmp_path, plan_fingerprint.scenarios()["combo/all_modules"])
    result = subprocess.run(
        [
            SNAKEMAKE,
            "-s",
            str(ROOT / "workflow/Snakefile"),
            "--configfile",
            str(config),
            "--directory",
            str(tmp_path / "runs/a"),
            "--runtime-source-cache-path",
            str(tmp_path / "cache"),
            "--cores",
            "1",
            "--rerun-triggers",
            "mtime",
            "--dry-run",
            "--strict-dag-evaluation",
            "functions",
            "cyclic-graph",
            "periodic-wildcards",
        ],
        capture_output=True,
        text=True,
        timeout=plan_fingerprint.TIMEOUT,
        env=dict(os.environ, VIROME_INSPECT_FILE=str(tmp_path / "inspection.json")),
    )
    assert result.returncode == 0, result.stdout[-3000:] + result.stderr[-3000:]
