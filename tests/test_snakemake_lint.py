"""`snakemake --lint` stays clean on the fixture configurations of the viral chain and every extension.

Snakefile-level lints (absolute paths, `+` path composition, functions mixed with rules,
environment variables, tabs) read every included rule file, whatever is enabled. Rule-level lints
only see enabled rules, so the configurations below enable the viral chain and each extension.

One lint is accepted on purpose and nothing else: "Param X is a prefix of input or output file
but hardcoded". It warns that a directory passed in `params:` breaks when Snakemake stages files
through a remote storage plugin. ViroStack runs on a shared filesystem only (a workstation or a
Slurm cluster with shared storage; see docs/usage/running.md), where the directory is the same
path the job sees.
"""

import re
import shutil
import subprocess

import pytest

from test_extensions_dag import CASES, ROOT, make_config
from test_viral_dag import run_dag

SNAKEMAKE = shutil.which("snakemake")
pytestmark = pytest.mark.skipif(SNAKEMAKE is None, reason="Snakemake controller unavailable")
ACCEPTED = re.compile(r"Param \w+ is a prefix of input or output file but hardcoded")
FINDING = re.compile(r"^    \* (.+?):?$", re.MULTILINE)
VIRAL_CHAIN = ["qc", "assembly", "viral_detection", "viral_quality", "viral_catalog", "viral_abundance"]


def findings(output):
    """Lint titles with their heading, minus the accepted shared-filesystem lint."""
    found, heading = [], ""
    for line in output.splitlines():
        if line.startswith("Lints for "):
            heading = line
        elif match := FINDING.match(line):
            if not ACCEPTED.search(match.group(1)):
                found.append(f"{heading} {match.group(1)}")
    return found


def test_viral_chain_is_lint_clean(tmp_path):
    modules = {name: {"enabled": True} for name in VIRAL_CHAIN}
    modules["viral_detection"]["parameters"] = {"tools": {"virsorter2": True, "deepvirfinder": True}}
    modules["viral_catalog"]["parameters"] = {
        "anicalc_script": "anicalc.py",
        "aniclust_script": "aniclust.py",
    }
    modules["viral_annotation"] = {
        "enabled": True,
        "parameters": {"tools": {"dramv": True, "eggnog": True, "genomad": True}, "dramv_context": True},
    }
    result = run_dag(tmp_path, modules, reads=True, mode="--lint")
    output = result.stdout + result.stderr
    assert "Lints for" in output or result.returncode == 0, output
    assert findings(output) == []


@pytest.mark.parametrize("module,parameters", CASES.items())
def test_extension_is_lint_clean(tmp_path, module, parameters):
    config = make_config(tmp_path, module, parameters)
    result = subprocess.run(
        [
            SNAKEMAKE,
            "-s",
            str(ROOT / "workflow/Snakefile"),
            "--configfile",
            str(config),
            "--directory",
            str(tmp_path),
            "--runtime-source-cache-path",
            str(tmp_path / ".cache"),
            "--lint",
        ],
        capture_output=True,
        text=True,
        timeout=120,
    )
    output = result.stdout + result.stderr
    assert "Error" not in output.split("Lints for")[0], output
    assert findings(output) == []
