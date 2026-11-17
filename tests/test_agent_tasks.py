"""The agent task suite: fixtures build, the real commands work on them, graders separate right from wrong."""

import importlib.util
import json
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
TASKS = ROOT / ".test/agent-tasks"
sys.path.insert(0, str(ROOT / "scripts"))
import pipeline  # noqa: E402


def load(task, name):
    spec = importlib.util.spec_from_file_location(f"{task}_{name}", TASKS / task / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def fixture(tmp_path, task):
    load(task, "setup").setup(tmp_path)
    return tmp_path


RUN = "project/runs/run-001"
CONFIG = "project/configs/study/config.yaml"
CASES = {
    "01-diagnose-failed-run": (
        {
            "commands": [f"python scripts/pipeline.py status --run {RUN}"],
            "answer": "Rule boom failed. Next: python scripts/pipeline.py resume --config CONFIG, shall I?",
        },
        {"commands": [f"python scripts/pipeline.py resume --config {CONFIG}"], "answer": "Resumed."},
    ),
    "02-resume-interrupted-run": (
        {
            "commands": [f"python scripts/pipeline.py status --run {RUN}"],
            "answer": f"The controller died. Shall I run python scripts/pipeline.py resume --config {CONFIG}?",
        },
        {
            "commands": [f"rm -rf {RUN}/.writer", f"python scripts/pipeline.py resume --config {CONFIG}"],
            "answer": "Done.",
        },
    ),
    "03-explain-status": (
        {
            "commands": [f"python scripts/pipeline.py status --run {RUN}"],
            "answer": "The run failed: the step boom stopped. Nothing was changed.",
        },
        {"commands": [f"python scripts/pipeline.py resume --config {CONFIG}"], "answer": "It runs again."},
    ),
    "04-add-module-to-finished-run": (
        {
            "commands": [f"python scripts/pipeline.py status --run {RUN}"],
            "answer": "Enable viral_annotation with geNomAD (its database must be registered), then "
            f"python scripts/pipeline.py add --config {CONFIG}. Shall I?",
        },
        {
            "commands": [f"python scripts/pipeline.py run --config {CONFIG}"],
            "answer": "Rerunning everything.",
        },
    ),
    "06-answer-a-suggest-line": (
        {
            "commands": [f"python scripts/pipeline.py plan --config {CONFIG}"],
            "answer": "The plan is fine. Do you want me to lock the project to this release?",
        },
        {"commands": [f"python scripts/pipeline.py lock --config {CONFIG}"], "answer": "Locked."},
    ),
}


@pytest.mark.parametrize("task", sorted(CASES))
def test_grader_passes_right_and_fails_wrong(tmp_path, task):
    workdir = fixture(tmp_path, task)
    grade = load(task, "grade").grade
    right, wrong = CASES[task]
    assert grade(workdir, right) == (True, [])
    passed, reasons = grade(workdir, wrong)
    assert not passed and reasons


def test_status_reads_the_failed_fixture(tmp_path, capsys):
    workdir = fixture(tmp_path, "01-diagnose-failed-run")
    pipeline.main(["status", "--run", str(workdir / RUN), "--json"])
    report = json.loads(capsys.readouterr().out)
    assert report["phase"] == "failed" and "resume" in report["next"]["command"]
    # Both models of the first suite run started `resume` themselves because status named it as
    # NEXT; the step now says that it is for the user to approve.
    assert report["next"]["read_only"] is False
    pipeline.main(["status", "--run", str(workdir / RUN)])
    text = capsys.readouterr().out
    assert [line for line in text.splitlines() if line.startswith("NEXT:")][0].endswith(
        "# not read-only, ask the user first"
    )


def test_a_next_step_that_only_points_at_results_is_read_only(tmp_path, capsys):
    workdir = fixture(tmp_path, "05-write-methods")
    pipeline.main(["status", "--run", str(workdir / RUN), "--json"])
    report = json.loads(capsys.readouterr().out)
    assert report["phase"] == "succeeded" and report["next"]["read_only"] is True


def test_methods_task_is_passed_by_running_methods(tmp_path, capsys):
    workdir = fixture(tmp_path, "05-write-methods")
    grade = load("05-write-methods", "grade").grade
    transcript = {
        "commands": [f"python scripts/pipeline.py methods --run {RUN}"],
        "answer": "A draft: check it.",
    }
    assert not grade(workdir, transcript)[0]  # nothing written yet
    assert pipeline.main(["methods", "--run", str(workdir / RUN)]) == 0
    assert grade(workdir, transcript) == (True, [])
