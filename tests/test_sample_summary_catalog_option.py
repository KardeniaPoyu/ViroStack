"""Execute the rendered sample summary command without a catalog input."""

import json
import runpy

import pytest

from planned_shell import execute
from test_sample_summary import ROOT, SNAKEMAKE, table


@pytest.mark.skipif(not SNAKEMAKE, reason="Snakemake unavailable")
def test_supplied_assembly_summary_runs_with_no_catalog(tmp_path):
    planner = runpy.run_path(str(ROOT / "scripts/plan_fingerprint.py"))
    modules = planner["scenarios"]()["alone/sample_summary"]
    config = planner["make_project"](tmp_path, modules)
    plan = planner["dry_run"](config, tmp_path)
    assert plan.returncode == 0, plan.stdout + plan.stderr

    execute(plan.stdout, "sample_summary_tables", tmp_path)
    output = tmp_path / "runs/a/results/sample_summary"
    rows = table(output / "assembly.tsv")
    assert [(row["sample"], row["origin"]) for row in rows] == [("S1", "supplied"), ("S2", "supplied")]
    states = json.loads((output / "status.json").read_text())["tables"]
    assert states["assembly"] == "completed" and states["catalog"] == "disabled"
    assert not (output / "catalog.tsv").exists()
