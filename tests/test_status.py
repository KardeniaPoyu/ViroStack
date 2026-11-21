import hashlib
import json
import os
import subprocess
import sys
from pathlib import Path

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow/scripts"))
from control.config import load_context
from control.identity import IdentityError, begin_attempt, finish_attempt
from control.release import create_release
from control.status import build_report, host_name, recover_stale_guard, render_text

FIXTURE = ROOT / "tests/fixtures/snakemake9_failed.log"
IDENTITY = {"method": "a", "project_id": "study", "modules": {"qc": {}}}
REPORT_ONLY = {"modules": {"report": {"enabled": True}}}


@pytest.fixture
def release(tmp_path):
    repo = tmp_path / "repo"
    (repo / "workflow/scripts").mkdir(parents=True)
    (repo / "workflow/Snakefile").write_text("# fixture\n")
    (repo / "scripts").mkdir()
    (repo / "scripts/pipeline.py").write_text("# fixture\n")
    plugin = repo / "modules/fixture_plugin"
    plugin.mkdir(parents=True)
    (plugin / "module.yaml").write_text(
        "name: fixture_plugin\n"
        "provides:\n"
        "  saved_state:\n"
        "    type: status@1\n"
        "    files: {record: products/readiness.json}\n"
        "    when: {setting: publish, equals: true}\n"
    )
    return create_release(repo, tmp_path / "releases")


def start(run, release, config=None):
    config = config or {"modules": {"qc": {"enabled": True}}}
    return begin_attempt(run, IDENTITY, config, release)


def dead_pid():
    process = subprocess.Popen([sys.executable, "-c", "pass"])
    process.wait()
    return process.pid


def edit_owner(run, **changes):
    path = run / ".writer/owner.json"
    owner = json.loads(path.read_text())
    path.write_text(json.dumps({**owner, **changes}))


def write_failure_log(run):
    log_dir = run / ".snakemake/log"
    log_dir.mkdir(parents=True, exist_ok=True)
    (log_dir / "2026-11-10T140233.snakemake.log").write_text(FIXTURE.read_text())
    tool_log = run / "logs/boom/s1.log"
    tool_log.parent.mkdir(parents=True, exist_ok=True)
    tool_log.write_text("\n".join(f"line {i}" for i in range(100)) + "\ntool exploded\n")


def tree(run):
    files = {
        str(p.relative_to(run)): (p.stat().st_mtime_ns, hashlib.sha256(p.read_bytes()).hexdigest())
        for p in run.rglob("*")
        if p.is_file()
    }
    return files, sorted(str(p.relative_to(run)) for p in run.rglob("*") if p.is_dir())


def test_fresh_run_without_attempts(tmp_path):
    run = tmp_path / "run"
    run.mkdir()
    report = build_report(run)
    assert report["phase"] == "not_started"
    assert report["attempts"]["count"] == 0
    assert report["guard"] == {"present": False}
    assert report["next"]["command"].endswith("run --config CONFIG")
    assert render_text(report).splitlines()[-1].startswith("NEXT: ")


def test_not_a_run_directory_is_an_error(tmp_path):
    with pytest.raises(IdentityError, match="Not a run directory"):
        build_report(tmp_path / "missing")


def test_running_attempt_with_live_guard(tmp_path, release):
    run = tmp_path / "run"
    attempt = start(run, release)
    report = build_report(run)
    assert report["phase"] == "running"
    assert report["guard"]["liveness"] == "alive"
    assert report["guard"]["owner"]["pid"] == os.getpid()
    assert report["attempts"]["latest"]["attempt"] == attempt
    assert report["attempts"]["latest"]["state"] == "running"
    assert report["next"]["command"] == "wait"
    assert report["identity"]["release"]["state"] == "verified"
    assert report["identity"]["project"] == "study"
    assert report["modules"] == {"qc": "unknown"}


def test_stale_guard_recommends_resume(tmp_path, release):
    run = tmp_path / "run"
    start(run, release)
    edit_owner(run, pid=dead_pid())
    report = build_report(run)
    assert report["phase"] == "interrupted"
    assert report["next"]["rule"] == "stale_guard"
    assert report["guard"]["liveness"] == "dead"
    assert "resume --config" in report["next"]["command"]


def test_guard_from_other_host_is_unknown(tmp_path, release):
    run = tmp_path / "run"
    start(run, release)
    edit_owner(run, hostname="other-node", pid=dead_pid())
    report = build_report(run, scheduler=lambda ids: {})
    assert report["guard"]["liveness"] == "unknown_other_host"
    assert report["phase"] == "unknown"
    assert report["next"]["rule"] == "guard_other_host"
    assert "other-node" in report["next"]["why"]


def test_unreadable_guard_owner(tmp_path):
    run = tmp_path / "run"
    (run / ".writer").mkdir(parents=True)
    report = build_report(run)
    assert report["phase"] == "unknown"
    assert report["next"]["rule"] == "guard_unreadable"
    with pytest.raises(IdentityError, match="unreadable"):
        recover_stale_guard(run)


def test_failed_attempt_names_rule_wildcards_and_bounded_log(tmp_path, release):
    run = tmp_path / "run"
    attempt = start(run, release)
    write_failure_log(run)
    finish_attempt(run, attempt, "failed")
    report = build_report(run)
    assert report["phase"] == "failed"
    assert report["next"]["command"].endswith("resume --config CONFIG")
    jobs = {job["jobid"]: job for job in report["failed_jobs"]}
    assert set(jobs) == {"1", "2"}
    assert jobs["1"]["rule"] == "boom"
    assert jobs["1"]["wildcards"] == {"s": "s1"}
    tail = jobs["1"]["log_tails"]["logs/boom/s1.log"]
    assert len(tail) == 20
    assert tail[-1] == "tool exploded"
    assert jobs["2"]["log_tails"]["logs/boom/s2.log"] is None
    assert (
        report["identity"]["config_snapshot"]["path"]
        == "/project/.workflow/configurations/abc123/config.yaml"
    )
    assert "rule boom" in render_text(report)


def test_failed_attempts_stay_visible_after_retry(tmp_path, release):
    run = tmp_path / "run"
    first = start(run, release)
    finish_attempt(run, first, "failed")
    second = start(run, release)
    finish_attempt(run, second, "succeeded")
    report = build_report(run)
    states = [item["state"] for item in report["attempts"]["all"]]
    assert states == ["failed", "succeeded"]
    assert report["phase"] == "succeeded"
    assert "results" in report["next"]["command"]


def test_completed_run_reports_module_states(tmp_path, release):
    run = tmp_path / "run"
    attempt = start(run, release)
    (run / "results/qc").mkdir(exist_ok=True)
    (run / "results/qc/status.json").write_text(json.dumps({"state": "succeeded"}))
    finish_attempt(run, attempt, "succeeded")
    report = build_report(run)
    assert report["modules"] == {"qc": "completed"}
    assert report["guard"]["present"] is False


@pytest.mark.parametrize("publish", [True, False])
def test_status_reads_declared_product_from_the_recorded_release(tmp_path, release, publish):
    run = tmp_path / "run"
    config = {"modules": {"fixture_plugin": {"enabled": True, "parameters": {"publish": publish}}}}
    attempt = start(run, release, config)
    record = run / "results/fixture_plugin/products/readiness.json"
    record.parent.mkdir(parents=True)
    record.write_text(json.dumps({"state": "completed"}))
    finish_attempt(run, attempt, "succeeded")

    report = build_report(run)

    assert report["modules"] == {"fixture_plugin": "completed" if publish else "unknown"}


def test_product_receipts_are_not_counted_as_sample_states(tmp_path):
    repo = tmp_path / "repo"
    (repo / "workflow/scripts").mkdir(parents=True)
    (repo / "workflow/Snakefile").write_text("# fixture\n")
    (repo / "scripts").mkdir()
    (repo / "scripts/pipeline.py").write_text("# fixture\n")
    plugin = repo / "modules/fixture_features"
    plugin.mkdir(parents=True)
    (plugin / "module.yaml").write_text(
        "name: fixture_features\n"
        "provides:\n"
        "  features:\n"
        "    type: votu_features@1\n"
        "    table: products/features.tsv\n"
        "    status: products/features.status.json\n"
        "    fields:\n"
        "      score: {type: number, unit: score}\n"
    )
    frozen = create_release(repo, tmp_path / "releases")
    run = tmp_path / "run"
    config = {"modules": {"fixture_features": {"enabled": True, "parameters": {}}}}
    attempt = start(run, frozen, config)
    base = run / "results/fixture_features"
    (base / "products").mkdir(parents=True)
    for sample in ("S1", "S2"):
        (base / f"{sample}.status.json").write_text(json.dumps({"state": "empty_candidates"}))
    # The product receipt is a table receipt, not a job state: it says the (empty) table was published.
    (base / "products/features.status.json").write_text(json.dumps({"state": "completed"}))
    finish_attempt(run, attempt, "succeeded")

    assert build_report(run)["modules"] == {"fixture_features": "empty_candidates"}

    # With nothing else to read, the receipt still states what the module produced.
    for sample in ("S1", "S2"):
        (base / f"{sample}.status.json").unlink()
    assert build_report(run)["modules"] == {"fixture_features": "completed"}


def test_interrupted_attempt_without_guard(tmp_path, release):
    run = tmp_path / "run"
    attempt = start(run, release)
    (run / ".writer/owner.json").unlink()
    (run / ".writer").rmdir()
    report = build_report(run)
    assert report["attempts"]["latest"]["attempt"] == attempt
    assert report["attempts"]["latest"]["state"] == "interrupted"
    assert report["phase"] == "interrupted"
    assert report["next"]["rule"] == "interrupted"
    assert report["next"]["command"].endswith("resume --config CONFIG")


def test_modified_release_blocks_resume(tmp_path, release):
    run = tmp_path / "run"
    attempt = start(run, release)
    finish_attempt(run, attempt, "failed")
    target = release / "workflow/Snakefile"
    target.chmod(0o644)
    target.write_text("# changed\n")
    report = build_report(run)
    assert report["identity"]["release"]["state"] == "not_verified"
    assert report["next"]["rule"] == "release_not_verified"
    assert "new run.directory" in report["next"]["command"]


def make_project(tmp_path):
    base = tmp_path / "study"
    (base / "configs").mkdir(parents=True)
    (base / "samples.tsv").write_text("sample\tcontigs\nS1\tassembly.fa\n")
    (base / "assembly.fa").write_text(">x\nACGT\n")
    config = {
        "schema_version": 1,
        "project": {"id": "study", "root": ".."},
        "assay": "metagenome",
        "samples": "samples.tsv",
        "run": {"directory": "runs/one"},
        "modules": {},
    }
    file = base / "configs/config.yaml"
    file.write_text(yaml.safe_dump(config))
    return file


def test_changed_config_recommends_new_run(tmp_path, release):
    file = make_project(tmp_path)
    ctx = load_context(file, ROOT)
    frozen = tmp_path / "frozen-samples.tsv"
    frozen.write_text("sample\tcontigs\nS1\t" + ctx.sample_rows["S1"]["contigs"] + "\n")
    recorded = {**json.loads(json.dumps(ctx.config)), "samples": str(frozen)}
    attempt = start(ctx.run, release, recorded)
    finish_attempt(ctx.run, attempt, "failed")
    same = build_report(ctx.run, file, ROOT)
    assert same["config_drift"] == {
        "checked": True,
        "changed": False,
        "differences": [],
        "added_modules": [],
        "newly_enabled": [],
    }
    assert same["next"]["rule"] == "failed"
    raw = yaml.safe_load(file.read_text())
    raw["assay"] = "virome"
    file.write_text(yaml.safe_dump(raw))
    changed = build_report(ctx.run, file, ROOT)
    assert changed["config_drift"]["differences"] == ["assay"]
    assert changed["next"]["rule"] == "config_changed"
    assert "new run.directory" in changed["next"]["command"]


def test_status_never_writes(tmp_path, release):
    run = tmp_path / "run"
    attempt = start(run, release)
    write_failure_log(run)
    finish_attempt(run, attempt, "failed")
    start(run, release)
    before = tree(run)
    build_report(run)
    render_text(build_report(run))
    assert tree(run) == before


def test_recover_refuses_live_process(tmp_path, release):
    run = tmp_path / "run"
    start(run, release)
    with pytest.raises(IdentityError, match="alive"):
        recover_stale_guard(run)
    assert (run / ".writer/owner.json").is_file()


def test_recover_refuses_other_host(tmp_path, release):
    run = tmp_path / "run"
    start(run, release)
    edit_owner(run, hostname="other-node", pid=dead_pid())
    with pytest.raises(IdentityError, match="other-node"):
        recover_stale_guard(run)
    assert (run / ".writer").is_dir()


def test_recover_without_a_guard_does_nothing(tmp_path):
    run = tmp_path / "run"
    run.mkdir()
    assert recover_stale_guard(run) is None


def test_recover_clears_stale_guard_and_records_provenance(tmp_path, release):
    run = tmp_path / "run"
    attempt = start(run, release)
    edit_owner(run, pid=dead_pid())
    event = recover_stale_guard(run)
    assert not (run / ".writer").exists()
    record = json.loads(event.read_text())
    assert record["owner"]["attempt"] == attempt
    assert record["released_on"] == host_name()
    attempt_record = json.loads((run / "provenance/attempts" / attempt / "record.json").read_text())
    assert attempt_record["state"] == "failed"
    assert attempt_record["interrupted"] is True
    assert json.loads((run / "provenance/latest-attempt.json").read_text()) == {
        "attempt": attempt,
        "state": "failed",
    }
    report = build_report(run)
    assert report["phase"] == "interrupted"
    assert report["attempts"]["latest"]["interrupted"] is True
    assert start(run, release) != attempt


def load_pipeline():
    import importlib.util

    spec = importlib.util.spec_from_file_location("pipeline_cli", ROOT / "scripts/pipeline.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_cli_status_json_and_exit_codes(tmp_path, release, capsys):
    cli = load_pipeline()
    run = tmp_path / "run"
    start(run, release)
    assert cli.main(["status", "--run", str(run), "--json"]) == 0
    assert json.loads(capsys.readouterr().out)["phase"] == "running"
    assert cli.main(["status", "--run", str(tmp_path / "nope")]) == 2
    assert cli.main(["release-guard", "--run", str(run), "--confirm-stale"]) == 2
    assert "removed" in capsys.readouterr().err


def test_diagnose_case_names_failed_rule_and_log(tmp_path, release):
    from control.diagnostics import create_case

    project = tmp_path / "proj"
    run = project / "runs/one"
    attempt = start(run, release)
    write_failure_log(run)
    finish_attempt(run, attempt, "failed")
    case = create_case(project, run, "case-001")
    jobs = json.loads((case / "status.json").read_text())["failed_jobs"]
    assert {job["rule"] for job in jobs} == {"boom"}
    assert jobs[0]["logs"] == ["logs/boom/" + jobs[0]["wildcards"]["s"] + ".log"]


def resume_with(tmp_path, monkeypatch, run, release):
    from types import SimpleNamespace

    cli = load_pipeline()
    ctx = SimpleNamespace(
        project=tmp_path,
        run=run,
        input_paths=set(),
        sample_rows={},
        work=lambda *parts: str(run / "work/tmp"),
        config=REPORT_ONLY,
        enabled=lambda name: True,
        needs_native_runtime=lambda: False,
    )
    monkeypatch.setattr(cli, "inspect_configuration", lambda source, args: (ctx, {"missing_paths": []}))
    monkeypatch.setattr(cli, "disk_errors", lambda ctx: [])
    monkeypatch.setattr(cli, "intake_errors", lambda ctx: [])
    monkeypatch.setattr(cli, "create_release", lambda repo, out: release)
    monkeypatch.setattr(cli, "freeze_configuration", lambda ctx: tmp_path / "frozen.yaml")
    monkeypatch.setattr(cli, "snakemake", lambda *args, **kwargs: ["snakemake"])
    calls = []
    monkeypatch.setattr(cli.subprocess, "call", lambda command, **options: calls.append(command) or 0)
    return cli, calls


def test_resume_records_interruption_of_dead_same_host_writer_and_continues(tmp_path, release, monkeypatch):
    run = tmp_path / "run"
    attempt = start(run, release, REPORT_ONLY)
    edit_owner(run, pid=dead_pid())
    cli, calls = resume_with(tmp_path, monkeypatch, run, release)
    assert cli.main(["resume", "--config", str(tmp_path / "c.yaml")]) == 0
    assert calls and not (run / ".writer").exists()
    record = json.loads((run / "provenance/attempts" / attempt / "record.json").read_text())
    assert (record["state"], record["interrupted"]) == ("failed", True)
    assert list((run / "provenance/guard-releases").glob("*.json"))


@pytest.mark.parametrize("owner", [{}, {"hostname": "other-node", "pid": 1}])
def test_resume_refuses_live_or_foreign_writer(tmp_path, release, monkeypatch, capsys, owner):
    run = tmp_path / "run"
    start(run, release, REPORT_ONLY)
    if owner:
        edit_owner(run, **owner)
    cli, calls = resume_with(tmp_path, monkeypatch, run, release)
    assert cli.main(["resume", "--config", str(tmp_path / "c.yaml")]) == 2
    assert "IDN005" in capsys.readouterr().err
    assert not calls and (run / ".writer").is_dir()
