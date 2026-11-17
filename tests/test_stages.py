"""Optional stages: data-only stops that pass `--until stage_NAME` and never change identity."""

import shutil
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow/scripts"))
from control.append import check_state  # noqa: E402
from control.config import MODULES  # noqa: E402
from control.identity import IdentityError, begin_attempt, finish_attempt  # noqa: E402
from control.stages import (  # noqa: E402
    load_stages,
    module_of_target,
    next_stage,
    stage_targets,
    until_arguments,
)
from control.status import build_report  # noqa: E402
from test_status import IDENTITY, release  # noqa: E402,F401
from test_viral_dag import run_dag  # noqa: E402

STAGES = load_stages(ROOT, MODULES)
NAMES = [name for name, _ in STAGES]
SEVERAL = {"modules": {name: {"enabled": True} for name in ("qc", "viral_detection", "report")}}
CHAIN = ["qc", "assembly", "viral_detection", "viral_quality", "viral_catalog", "viral_abundance"]


def test_every_module_is_in_exactly_one_stage_and_report_is_last():
    listed = [module for _, members in STAGES for module in members]
    assert sorted(listed) == sorted(MODULES)
    assert "report" in STAGES[-1][1]


def test_targets_map_to_cumulative_stages(tmp_path):
    run = tmp_path / "run"
    targets = [str(run / "results/qc/S1/status.json"), str(run / "results/viral_catalog/catalog.fna")]
    targets.append(str(run / "report/index.html"))
    cumulative = stage_targets(STAGES, targets, run)
    assert cumulative["reads"] == targets[:1]
    assert cumulative["viruses"] == targets[:2]
    assert cumulative[NAMES[-1]] == targets
    with pytest.raises(ValueError):
        module_of_target(str(run / "work/x"), run)


def test_until_arguments_and_next_stage():
    assert until_arguments(STAGES, None) == []
    assert until_arguments(STAGES, NAMES[-1]) == []
    assert until_arguments(STAGES, "viruses") == ["--until", "stage_viruses"]
    with pytest.raises(ValueError):
        until_arguments(STAGES, "nope")
    assert next_stage(STAGES, ["stage_reads"]) == "viruses"
    assert next_stage(STAGES, ["some_rule"]) is None


@pytest.mark.skipif(shutil.which("snakemake") is None, reason="Snakemake controller unavailable")
@pytest.mark.parametrize(
    "stage,present,absent",
    [
        ("reads", ["assemble_reads"], ["viral_caller", "viral_read_mapping"]),
        ("viruses", ["viral_caller", "build_viral_catalog"], ["viral_read_mapping"]),
        ("quantify", ["viral_read_mapping"], []),
    ],
)
def test_stage_plans_only_what_it_needs(tmp_path, stage, present, absent):
    modules = {name: {"enabled": True} for name in CHAIN}
    modules["viral_detection"]["parameters"] = {"tools": {"virsorter2": True}}
    modules["viral_catalog"]["parameters"] = {
        "anicalc_script": "anicalc.py",
        "aniclust_script": "aniclust.py",
    }
    planned = run_dag(tmp_path, modules, reads=True, extra=("--until", f"stage_{stage}"))
    assert planned.returncode == 0, planned.stdout + planned.stderr
    for rule in [*present, f"stage_{stage}"]:
        assert f"rule {rule}:" in planned.stdout, rule
    for rule in absent:
        assert f"rule {rule}:" not in planned.stdout, rule


def test_status_reports_stage_stop_and_next_stage(tmp_path, release):  # noqa: F811
    run = tmp_path / "run"
    attempt = begin_attempt(run, IDENTITY, SEVERAL, release, until=["stage_reads"])
    finish_attempt(run, attempt, "succeeded")
    report = build_report(run)
    assert report["phase"] == "stage_complete"
    assert report["next"]["rule"] == "stage_complete"
    assert report["next"]["command"].endswith("resume --config CONFIG --stage viruses")
    with pytest.raises(IdentityError, match="stopped at a stage"):
        check_state(run)


def test_stop_before_last_stage_resumes_without_flag(tmp_path, release):  # noqa: F811
    run = tmp_path / "run"
    before_last = f"stage_{NAMES[-2]}"
    attempt = begin_attempt(run, IDENTITY, SEVERAL, release, until=[before_last])
    finish_attempt(run, attempt, "succeeded")
    assert build_report(run)["next"]["command"].endswith("resume --config CONFIG")


def test_a_stage_with_nothing_enabled_after_it_is_the_whole_run():
    enabled = ["qc", "assembly", "viral_detection", "viral_catalog"]
    assert until_arguments(STAGES, "reads", enabled) == ["--until", "stage_reads"]
    assert until_arguments(STAGES, "viruses", enabled) == []
    assert next_stage(STAGES, ["stage_reads"], ["qc", "mag_binning"]) == "mags"
    assert next_stage(STAGES, ["stage_reads"], ["qc"]) is None


def test_brief_line_of_a_stage_stop_counts_the_stage_as_done():
    from control.monitor import brief_line

    report = {
        "run": "/p/runs/r1",
        "phase": "stage_complete",
        "progress": {"done": 4, "total": 31, "percent": 12.9},
        "failed_jobs": [],
        "running_jobs": {"count": 0},
        "timing": {"elapsed_seconds": 1, "eta_seconds": None},
        "next": {"command": "python scripts/pipeline.py resume --config CONFIG --stage viruses"},
    }
    assert "| 4/4 steps (100.0%) |" in brief_line(report)


@pytest.mark.skipif(shutil.which("snakemake") is None, reason="Snakemake controller unavailable")
def test_viruses_stage_does_not_pull_annotation_for_contamination_flags(tmp_path):
    """contamination_flags reads geNomAD/DRAM-v tables, so it sits in `annotate`, not `viruses`."""
    modules = {name: {"enabled": True} for name in [*CHAIN, "viral_annotation", "contamination_flags"]}
    modules["viral_detection"]["parameters"] = {"tools": {"virsorter2": True}}
    modules["viral_catalog"]["parameters"] = {
        "anicalc_script": "anicalc.py",
        "aniclust_script": "aniclust.py",
    }
    modules["viral_annotation"]["parameters"] = {"tools": {"genomad": True, "dramv": True}}
    for name in ["viruses", "annotate"]:
        (tmp_path / name).mkdir()
    viruses = run_dag(tmp_path / "viruses", modules, reads=True, extra=("--until", "stage_viruses"))
    assert viruses.returncode == 0, viruses.stdout + viruses.stderr
    for rule in ["build_viral_catalog", "stage_viruses"]:
        assert f"rule {rule}:" in viruses.stdout, rule
    for rule in ["contamination_flags", "viral_annotation_genomad", "viral_annotation_tool"]:
        assert f"rule {rule}:" not in viruses.stdout, rule
    annotate = run_dag(tmp_path / "annotate", modules, reads=True, extra=("--until", "stage_annotate"))
    assert annotate.returncode == 0, annotate.stdout + annotate.stderr
    assert "rule contamination_flags:" in annotate.stdout
