"""microdiversity: the configured minimum coverage reaches inStrain compare as well as profile (audit V20).

inStrain 1.12.0 (the pinned version) gives `compare` the option `-c/--min_cov` (default 5) through its
variant-calling argument group, the same option `profile` uses. Dry runs only; inStrain is not run.
"""

import re
import shutil
import subprocess
from pathlib import Path

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]
SNAKEMAKE = shutil.which("snakemake")
pytestmark = pytest.mark.skipif(SNAKEMAKE is None, reason="Snakemake controller unavailable")


def commands(tmp_path, parameters):
    rows = ["sample\tread1\tread2"]
    for sample in ("s1", "s2"):
        for mate in (1, 2):
            (tmp_path / f"{sample}_{mate}.fq").write_text("@r\nACGT\n+\nIIII\n")
        rows.append(f"{sample}\t{sample}_1.fq\t{sample}_2.fq")
    (tmp_path / "samples.tsv").write_text("\n".join(rows) + "\n")
    (tmp_path / "viruses.fa").write_text(">v\nACGT\n")
    (tmp_path / "databases.yaml").write_text("{}\n")
    config = {
        "schema_version": 1,
        "project": {"id": "fixture", "root": str(tmp_path)},
        "assay": "metagenome",
        "samples": "samples.tsv",
        "run": {"directory": "runs/one"},
        "databases": "databases.yaml",
        "inputs": {"viral_catalog": "viruses.fa"},
        "modules": {"microdiversity": {"enabled": True, "parameters": parameters}},
    }
    (tmp_path / "config.yaml").write_text(yaml.safe_dump(config))
    result = subprocess.run(
        [
            SNAKEMAKE,
            "-s",
            str(ROOT / "workflow/Snakefile"),
            "--configfile",
            str(tmp_path / "config.yaml"),
            "--directory",
            str(tmp_path),
            "--runtime-source-cache-path",
            str(tmp_path / ".cache"),
            "--cores",
            "4",
            "--dry-run",
            "--printshellcmds",
            "--rerun-triggers",
            "mtime",
        ],
        capture_output=True,
        text=True,
        timeout=120,
    )
    assert result.returncode == 0, result.stdout + result.stderr
    return [line for line in result.stdout.splitlines() if re.search(r"\binStrain (profile|compare)\b", line)]


@pytest.mark.parametrize("coverage", [5, 12])
def test_profile_and_compare_use_the_configured_minimum_coverage(tmp_path, coverage):
    lines = commands(tmp_path, {"min_coverage": coverage, "compare": True})
    profiles = [line for line in lines if "inStrain profile" in line]
    compares = [line for line in lines if "inStrain compare" in line]
    assert len(profiles) == 2 and len(compares) == 1
    for line in profiles + compares:
        assert f"--min_cov {coverage} " in line, line


def test_methods_state_the_compare_coverage():
    import sys

    sys.path.insert(0, str(ROOT / "workflow/scripts"))
    from control.methods import microdiversity

    run = type("Run", (), {"reads": lambda self: "the quality-controlled reads"})()
    text = microdiversity(
        {"min_coverage": 12, "compare": True, "compare_scaffolds": None}, lambda name: name, run
    )
    assert "inStrain compare at the same minimum coverage of 12" in text
