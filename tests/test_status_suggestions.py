"""`suggestions` in the status report: one test per rule, none beside a wait/stop/ask `next`, schema-valid."""

import csv
import json
import shlex
import shutil
import sys
from pathlib import Path

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow/scripts"))
from control.config import load_context
from control.identity import begin_attempt, finish_attempt
from control.release import create_release
from control.status import TOOL, build_report, code_digest, render_text, suggest
from control.status_schema import QUIET_NEXT_RULES, SUGGESTION_LIMIT, validate

IDENTITY = {"method": "a", "project_id": "study", "modules": {"qc": {}}}


@pytest.fixture
def checkout(tmp_path):
    """A small source tree, its frozen release, and a run identity whose code matches that release."""
    repo = tmp_path / "repo"
    (repo / "workflow/scripts").mkdir(parents=True)
    (repo / "workflow/Snakefile").write_text("# fixture\n")
    (repo / "scripts").mkdir()
    (repo / "scripts/pipeline.py").write_text("# fixture\n")
    release = create_release(repo, tmp_path / "releases")
    files = json.loads((release / "release.json").read_text())["files"]
    return repo, release, {**IDENTITY, "code": code_digest(files)}


def finished(run, release, identity, state, until=()):
    attempt = begin_attempt(run, identity, {"modules": {"qc": {"enabled": True}}}, release, until=until)
    finish_attempt(run, attempt, state)
    return attempt


def checked(report):
    """Every report here must validate, and the text must end with NEXT then its SUGGEST lines."""
    assert validate(json.loads(json.dumps(report))) == []
    lines = render_text(report).splitlines()
    tail = lines[len(lines) - len(report["suggestions"]) - 1 :]
    ask = "" if report["next"]["read_only"] else "  # not read-only, ask the user first"
    assert tail[0] == f"NEXT: {report['next']['command']}{ask}"
    assert [line.split("  # ")[0] for line in tail[1:]] == [
        f"SUGGEST: {item['command']}" for item in report["suggestions"]
    ]
    return report["suggestions"]


def test_succeeded_run_suggests_the_methods_draft(tmp_path, checkout):
    repo, release, identity = checkout
    run = tmp_path / "project/runs/one"
    finished(run, release, identity, "succeeded")
    report = build_report(run, repo=repo)
    assert report["next"]["rule"] == "succeeded"
    (item,) = checked(report)
    assert item["rule"] == "methods_draft"
    assert item["command"] == f"{TOOL} methods --run {run.resolve()}"
    assert item["read_only"] is False
    assert "# not read-only, ask the user first;" in render_text(report)


def test_methods_needs_an_output_outside_project_runs(tmp_path, checkout):
    repo, release, identity = checkout
    run = tmp_path / "elsewhere"
    finished(run, release, identity, "succeeded")
    (item,) = checked(build_report(run, repo=repo))
    assert item["command"].endswith(f"methods --run {run.resolve()} --output DIR")


def project(tmp_path, modules):
    base = tmp_path / "study"
    (base / "configs").mkdir(parents=True, exist_ok=True)
    (base / "S1.candidates.fna").write_text(">S1\nACGTACGTAC\n")
    (base / "samples.tsv").write_text("sample\tviral_candidates\nS1\tS1.candidates.fna\n")
    file = base / "configs/config.yaml"
    write_config(file, modules)
    return file


def write_config(file, modules, assay="metagenome"):
    config = {
        "schema_version": 1,
        "project": {"id": "study", "root": ".."},
        "assay": assay,
        "samples": "samples.tsv",
        "run": {"directory": "runs/one"},
        "modules": modules,
    }
    file.write_text(yaml.safe_dump(config))


def record_run(tmp_path, file, release, state):
    """A run whose recorded effective configuration equals what ``file`` loads to now."""
    ctx = load_context(file, ROOT)
    frozen = tmp_path / "frozen-samples.tsv"
    with frozen.open("w", newline="") as handle:
        rows = list(ctx.sample_rows.values())
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    recorded = {**json.loads(json.dumps(ctx.config)), "samples": str(frozen)}
    attempt = begin_attempt(ctx.run, IDENTITY, recorded, release)
    finish_attempt(ctx.run, attempt, state)
    return ctx.run


CATALOG = {"viral_catalog": {"enabled": True}}
MORE = {"viral_catalog": {"enabled": True}, "sample_summary": {"enabled": True}}


def test_finished_run_rerun_with_more_modules_suggests_extend_dry_run(tmp_path, checkout):
    _, release, _ = checkout
    file = project(tmp_path, CATALOG)
    run = record_run(tmp_path, file, release, "succeeded")
    write_config(file, MORE, assay="virome")
    report = build_report(run, file, ROOT)
    assert report["next"]["rule"] == "config_changed"
    assert report["config_drift"]["newly_enabled"] == ["sample_summary"]
    assert report["config_drift"]["added_modules"] == []
    (item,) = checked(report)
    assert item["rule"] == "extend_reuse"
    assert item["command"] == (
        f"{TOOL} extend --from-run {run} --config {file} --output NEW.yaml --run NEW_RUN --dry-run"
    )
    assert item["read_only"] is True
    assert "sample_summary" in item["why"]


def test_suggested_commands_quote_paths_with_spaces(tmp_path, checkout):
    # Audit V60 quoted NEXT; the SUGGEST commands printed beside it must be copyable the same way.
    repo, release, identity = checkout
    run = tmp_path / "project dir/runs/one"
    finished(run, release, identity, "succeeded")
    (item,) = checked(build_report(run, repo=repo))
    assert shlex.split(item["command"]) == [
        "python",
        "scripts/pipeline.py",
        "methods",
        "--run",
        str(run.resolve()),
    ]

    spaced = tmp_path / "with space"
    spaced.mkdir()
    file = project(spaced, CATALOG)
    run = record_run(spaced, file, release, "succeeded")
    write_config(file, MORE, assay="virome")
    (item,) = checked(build_report(run, file, ROOT))
    assert item["rule"] == "extend_reuse"
    argv = shlex.split(item["command"])
    assert argv[argv.index("--from-run") + 1] == str(run)
    assert argv[argv.index("--config") + 1] == str(file)


def test_extend_is_not_suggested_for_a_pure_addition_or_an_unfinished_run(tmp_path, checkout):
    _, release, _ = checkout
    file = project(tmp_path, CATALOG)
    run = record_run(tmp_path, file, release, "succeeded")
    write_config(file, MORE)
    added = build_report(run, file, ROOT)
    assert added["next"]["rule"] == "modules_added"  # NEXT already says `add`
    assert checked(added) == []

    other = tmp_path / "failed"
    other.mkdir()
    file = project(other, CATALOG)
    run = record_run(other, file, release, "failed")
    write_config(file, MORE, assay="virome")
    report = build_report(run, file, ROOT)
    assert report["next"]["rule"] == "config_changed"
    assert checked(report) == []


def test_changed_checkout_suggests_resume_from_the_frozen_release(tmp_path, checkout):
    repo, release, identity = checkout
    run = tmp_path / "run"
    finished(run, release, identity, "failed")
    assert checked(build_report(run, repo=repo)) == []  # checkout still equals the run's code

    (repo / "workflow/Snakefile").write_text("# updated checkout\n")
    report = build_report(run, repo=repo)
    assert report["next"]["command"] == f"{TOOL} resume --config CONFIG"
    (item,) = checked(report)
    assert item["rule"] == "resume_frozen_release"
    assert item["command"] == f"python {release / 'scripts/pipeline.py'} resume --config CONFIG"
    assert item["read_only"] is False
    assert "IDN002" in item["why"]


def test_frozen_release_resume_keeps_the_stage_flag(tmp_path, checkout):
    repo, release, identity = checkout
    run = tmp_path / "run"
    attempt = begin_attempt(
        run,
        identity,
        {"modules": {n: {"enabled": True} for n in ("qc", "viral_detection", "report")}},
        release,
        until=["stage_reads"],
    )
    finish_attempt(run, attempt, "succeeded")
    (repo / "workflow/Snakefile").write_text("# updated checkout\n")
    report = build_report(run, repo=repo)
    assert report["next"]["rule"] == "stage_complete"
    (item,) = checked(report)
    assert (
        item["command"]
        == f"python {release / 'scripts/pipeline.py'}" + report["next"]["command"][len(TOOL) :]
    )
    assert item["command"].endswith("resume --config CONFIG --stage viruses")


def test_no_frozen_release_suggestion_without_recorded_code(tmp_path, checkout):
    repo, release, _ = checkout
    run = tmp_path / "run"
    finished(run, release, IDENTITY, "failed")  # an identity without `code` proves nothing
    (repo / "workflow/Snakefile").write_text("# updated checkout\n")
    assert checked(build_report(run, repo=repo)) == []


def test_no_suggestion_when_next_is_stop(tmp_path, checkout):
    repo, release, identity = checkout
    run = tmp_path / "run"
    begin_attempt(run, identity, {"modules": {"qc": {"enabled": True}}}, release)  # live guard: wait
    (repo / "workflow/Snakefile").write_text("# updated checkout\n")
    report = build_report(run, repo=repo)
    assert report["next"]["rule"] == "running"
    assert checked(report) == []
    assert "SUGGEST:" not in render_text(report)

    target = release / "workflow/Snakefile"  # broken release: NEXT says do not resume this run
    target.chmod(0o644)
    target.write_text("# changed\n")
    shutil.rmtree(run / ".writer")
    report = build_report(run, repo=repo)
    assert report["next"]["rule"] == "release_not_verified"
    assert checked(report) == []


def synthetic(rule, command):
    return {
        "run": "/p/runs/one",
        "next": {"rule": rule, "command": command, "why": ""},
        "config_drift": {"checked": True, "changed": True, "newly_enabled": ["x"], "differences": ["assay"]},
        "identity": {"release": {"state": "verified", "path": "/releases/abc"}},
    }


@pytest.mark.parametrize("rule", QUIET_NEXT_RULES)
def test_no_rule_fires_beside_a_wait_stop_or_ask_next(rule):
    def changed():
        raise AssertionError("the checkout must not even be hashed")

    report = synthetic(rule, f"{TOOL} resume --config CONFIG")
    assert suggest(report, "succeeded", "CONFIG", changed) == []


def test_suggestions_are_capped():
    report = synthetic("succeeded", "results are under /p/runs/one/results")
    assert len(suggest(report, "succeeded", "CONFIG", lambda: True)) <= SUGGESTION_LIMIT == 2


def test_stage_complete_reports_validate(tmp_path, checkout):
    repo, release, identity = checkout
    run = tmp_path / "run"
    begin = begin_attempt(
        run, identity, {"modules": {"qc": {"enabled": True}}}, release, until=["stage_reads"]
    )
    finish_attempt(run, begin, "succeeded")
    report = build_report(run, repo=repo)
    assert report["next"]["rule"] == "stage_complete"
    assert validate(json.loads(json.dumps(report))) == []


def test_monitoring_guide_says_how_to_relay_suggestions():
    text = (ROOT / "skills/virome-use/references/monitoring.md").read_text()
    assert "SUGGEST:" in text and "`suggestions[]`" in text and "read_only" in text
