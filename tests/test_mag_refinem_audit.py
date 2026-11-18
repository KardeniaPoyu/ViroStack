"""`mag_binning.refinem_audit: true` can be checked and planned (risk R18).

The audit tables used to be registered as run targets under `work/mag/refinem/`, which no stage
can own, so `check` and `plan` failed with RUN001. They are now delivered to
`results/mag_binning/refinem/`; `mag_select` still reads the work copies, and RefineM removes nothing.
"""

import importlib.util
import json
import re
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
PIPELINE = ROOT / "scripts/pipeline.py"
sys.path.insert(0, str(ROOT / "workflow/scripts"))
from control.config import MODULES as MODULE_NAMES  # noqa: E402
from control.stages import load_stages, stage_targets  # noqa: E402

SPEC = importlib.util.spec_from_file_location(
    "plan_fingerprint_for_refinem", ROOT / "scripts/plan_fingerprint.py"
)
pf = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(pf)

MODULES = {
    "mag_binning": {"enabled": True, "parameters": {"refinem_audit": True}},
    "mag_quality": {"enabled": True},
}
WORK = ("work/mag/refinem/stats/scaffold_stats.tsv", "work/mag/refinem/outliers/outliers.tsv")
DELIVERED = ("results/mag_binning/refinem/scaffold_stats.tsv", "results/mag_binning/refinem/outliers.tsv")

pytestmark = pytest.mark.skipif(shutil.which("snakemake") is None, reason="Snakemake controller unavailable")


def pipeline(command, config):
    return subprocess.run(
        [sys.executable, str(PIPELINE), command, "--config", str(config)], capture_output=True, text=True
    )


def blocks(plan):
    """Rule name -> text of each job block in a dry-run plan."""
    found = {}
    for match in re.finditer(r"^rule (\w+):\n(.*?)(?=^\S|\Z)", plan, flags=re.M | re.S):
        found.setdefault(match.group(1), []).append(match.group(2))
    return found


def test_refinem_audit_passes_check_and_plans_the_delivered_audit_tables(tmp_path):
    project = tmp_path / "project"
    config = pf.make_project(project, MODULES)
    check = pipeline("check", config)
    assert check.returncode == 0, check.stdout + check.stderr
    plan = pipeline("plan", config)
    assert plan.returncode == 0, plan.stdout + plan.stderr
    jobs = blocks(plan.stdout)
    for rule in ("mag_refinem", "mag_refinem_delivery", "mag_select"):
        assert len(jobs.get(rule, [])) == 1, rule
    (refinem,), (delivery,), (select,) = jobs["mag_refinem"], jobs["mag_refinem_delivery"], jobs["mag_select"]
    for path in WORK:
        assert path in refinem and path in delivery and path in select, path
    for path in DELIVERED:
        assert path in delivery, path

    # The run's targets (what `rule all` and the stage rules ask for) hold the delivered copies,
    # which the mags stage owns; the work tables stay intermediate.
    assert pf.dry_run(config, project).returncode == 0
    run = project / "runs/a"
    targets = json.loads((project / "inspection.json").read_text())["targets"]
    for path in DELIVERED:
        assert str(run / path) in targets, path
    assert not [target for target in targets if "/work/" in target]
    mags = stage_targets(load_stages(ROOT, MODULE_NAMES), targets, run)["mags"]
    assert {str(run / path) for path in DELIVERED} <= set(mags)
