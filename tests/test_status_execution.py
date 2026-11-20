"""`status` builds every resume/add command with the execution options the latest attempt was started with.

`pipeline.py run/resume/add` hands the controller its resolved `--profile`, an explicit `--cores` and an
explicit `--conda-prefix` in VIROSTACK_EXECUTION; `begin_attempt` records them in the attempt record.
Without that, a printed `resume --config CONFIG` continues a Slurm run on the login node with one core.
"""

import json
import shlex
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow/scripts"))
sys.path.insert(0, str(ROOT / "tests"))
from control.detach import start_detached  # noqa: E402
from control.identity import begin_attempt, finish_attempt  # noqa: E402
from control.release import create_release  # noqa: E402
from control.status import TOOL, build_report, decide_next, render_text  # noqa: E402
from control.status_schema import validate  # noqa: E402
from test_status import dead_pid, edit_owner, load_pipeline  # noqa: E402
from test_status_suggestions import CATALOG, MORE, project, record_run, write_config  # noqa: E402

VARIABLE = "VIROSTACK_EXECUTION"
IDENTITY = {"method": "a", "project_id": "study", "modules": {"qc": {}}}
QC = {"modules": {"qc": {"enabled": True}}}
SEVERAL = {"modules": {name: {"enabled": True} for name in ("qc", "viral_detection", "report")}}
LOCAL = {"profile": None, "cores": None, "conda_prefix": None}


@pytest.fixture
def release(tmp_path):
    repo = tmp_path / "repo"
    (repo / "workflow/scripts").mkdir(parents=True)
    (repo / "workflow/Snakefile").write_text("# fixture\n")
    (repo / "scripts").mkdir()
    (repo / "scripts/pipeline.py").write_text("# fixture\n")
    return create_release(repo, tmp_path / "releases")


@pytest.fixture
def profile(tmp_path):
    directory = tmp_path / "study/profiles/slurm"
    directory.mkdir(parents=True)
    (directory / "config.yaml").write_text("executor: slurm\njobs: 50\n")
    return directory.resolve()


def slurm(profile, cores=None, conda_prefix=None):
    return {"profile": str(profile), "cores": cores, "conda_prefix": conda_prefix}


def controller(monkeypatch, execution):
    """The environment pipeline.py gives the controller; None: no variable (older releases, bare Snakemake)."""
    if execution is None:
        monkeypatch.delenv(VARIABLE, raising=False)
    else:
        monkeypatch.setenv(VARIABLE, execution if isinstance(execution, str) else json.dumps(execution))


def start(run, release, monkeypatch, execution, config=QC, until=()):
    controller(monkeypatch, execution)
    return begin_attempt(run, IDENTITY, config, release, until=until)


def interrupt(run):
    (run / ".writer/owner.json").unlink()
    (run / ".writer").rmdir()


def report_of(run, *args, **kwargs):
    """A schema-valid report whose text NEXT line and brief line both carry ``next.command``."""
    report = build_report(run, *args, **kwargs)
    assert validate(json.loads(json.dumps(report))) == []
    command = report["next"]["command"]
    (line,) = [line for line in render_text(report).splitlines() if line.startswith("NEXT: ")]
    assert line == f"NEXT: {command}  # not read-only, ask the user first"
    assert report["brief"].endswith(f"NEXT: {command}")
    return report


def test_interrupted_slurm_attempt_resumes_with_its_profile(tmp_path, release, profile, monkeypatch):
    run = tmp_path / "study/runs/one"
    start(run, release, monkeypatch, slurm(profile))
    interrupt(run)
    report = report_of(run)
    assert report["next"]["rule"] == "interrupted"
    assert report["next"]["command"] == f"{TOOL} resume --config CONFIG --profile {profile}"
    assert report["attempts"]["latest"]["execution"] == slurm(profile)
    assert "--profile" not in report["next"]["why"]  # recorded and still there: nothing to add


def test_stale_guard_resume_keeps_explicit_cores(tmp_path, release, monkeypatch):
    run = tmp_path / "run"
    start(run, release, monkeypatch, {"profile": None, "cores": 8, "conda_prefix": None})
    edit_owner(run, pid=dead_pid())
    report = report_of(run)
    assert report["next"]["rule"] == "stale_guard"
    assert report["next"]["command"] == f"{TOOL} resume --config CONFIG --cores 8"


def test_failed_attempt_keeps_profile_cores_and_conda_prefix(tmp_path, release, profile, monkeypatch):
    run = tmp_path / "run"
    prefix = tmp_path / "envs"
    attempt = start(run, release, monkeypatch, slurm(profile, cores=16, conda_prefix=str(prefix)))
    finish_attempt(run, attempt, "failed")
    report = report_of(run)
    assert report["next"]["rule"] == "failed"
    assert report["next"]["command"] == (
        f"{TOOL} resume --config CONFIG --profile {profile} --cores 16 --conda-prefix {prefix}"
    )


def test_failed_status_cli_quotes_resume_paths(tmp_path, release, monkeypatch):
    run = tmp_path / "run"
    profile = tmp_path / "Slurm Profile"
    profile.mkdir()
    prefix = tmp_path / "Conda Env"
    config = tmp_path / "project's config.yaml"
    config.write_text("modules: {}\n")
    execution = slurm(profile, cores=64, conda_prefix=str(prefix))
    attempt = start(run, release, monkeypatch, execution)
    finish_attempt(run, attempt, "failed")

    args = [sys.executable, str(ROOT / "scripts/pipeline.py"), "status", "--run", str(run)]
    report = json.loads(subprocess.run([*args, "--json"], check=True, capture_output=True).stdout)
    assert report["attempts"]["latest"]["execution"] == execution
    command = report["next"]["command"]
    brief = subprocess.run([*args, "--brief"], check=True, capture_output=True, text=True).stdout
    assert command in brief
    assert shlex.split(command) == [
        "python",
        "scripts/pipeline.py",
        "resume",
        "--config",
        "CONFIG",
        "--profile",
        str(profile),
        "--cores",
        "64",
        "--conda-prefix",
        str(prefix),
    ]
    # Giving status a config can change its decision. Exercise the same decision with an explicit path.
    explicit = decide_next(report, "failed", str(config))
    assert shlex.split(explicit["command"])[4] == str(config)


def test_local_attempt_resumes_without_execution_flags(tmp_path, release, monkeypatch):
    run = tmp_path / "run"
    attempt = start(run, release, monkeypatch, LOCAL)
    finish_attempt(run, attempt, "failed")
    report = report_of(run)
    assert report["attempts"]["latest"]["execution"] == LOCAL
    assert report["next"]["command"] == f"{TOOL} resume --config CONFIG"
    assert "--profile" not in report["next"]["why"]  # recorded: the run used one local core


@pytest.mark.parametrize("execution", [None, "not json", json.dumps({"profile": 3})])
def test_attempt_without_a_readable_record_says_to_pass_the_profile_again(
    tmp_path, release, monkeypatch, execution
):
    run = tmp_path / "run"
    attempt = start(run, release, monkeypatch, execution)
    finish_attempt(run, attempt, "failed")
    report = report_of(run)
    assert report["attempts"]["latest"]["execution"] is None
    assert report["next"]["command"] == f"{TOOL} resume --config CONFIG"
    assert "--profile" in report["next"]["why"] and "again" in report["next"]["why"]
    assert "one core" in report["next"]["why"]


def test_record_of_an_older_release_without_the_field_still_loads(tmp_path, release, monkeypatch):
    run = tmp_path / "run"
    attempt = start(run, release, monkeypatch, None)
    interrupt(run)
    path = run / "provenance/attempts" / attempt / "record.json"
    record = json.loads(path.read_text())
    record.pop("execution", None)
    path.write_text(json.dumps(record))
    report = report_of(run)
    assert report["next"]["rule"] == "interrupted"
    assert report["attempts"]["latest"]["execution"] is None
    assert report["next"]["command"] == f"{TOOL} resume --config CONFIG"
    assert "--profile" in report["next"]["why"]


def test_stage_complete_resume_keeps_profile_and_names_the_next_stage(
    tmp_path, release, profile, monkeypatch
):
    run = tmp_path / "run"
    attempt = start(run, release, monkeypatch, slurm(profile), config=SEVERAL, until=["stage_reads"])
    finish_attempt(run, attempt, "succeeded")
    report = report_of(run)
    assert report["next"]["rule"] == "stage_complete"
    assert report["next"]["command"] == f"{TOOL} resume --config CONFIG --profile {profile} --stage viruses"


def test_missing_profile_is_still_printed_and_named_in_why(tmp_path, release, profile, monkeypatch):
    run = tmp_path / "run"
    attempt = start(run, release, monkeypatch, slurm(profile))
    finish_attempt(run, attempt, "failed")
    (profile / "config.yaml").unlink()
    profile.rmdir()
    report = report_of(run)
    assert report["next"]["command"] == f"{TOOL} resume --config CONFIG --profile {profile}"
    assert str(profile) in report["next"]["why"] and "no longer exists" in report["next"]["why"]


def test_add_to_a_finished_slurm_run_keeps_its_profile(tmp_path, release, profile, monkeypatch):
    file = project(tmp_path, CATALOG)
    controller(monkeypatch, slurm(profile))
    run = record_run(tmp_path, file, release, "succeeded")
    write_config(file, MORE)
    report = report_of(run, file, ROOT)
    assert report["next"]["rule"] == "modules_added"
    assert report["next"]["command"] == f"{TOOL} add --config {file} --profile {profile}"


def test_guard_on_another_host_names_the_full_resume(tmp_path, release, profile, monkeypatch):
    run = tmp_path / "run"
    start(run, release, monkeypatch, slurm(profile))
    edit_owner(run, hostname="other-node", pid=dead_pid())
    report = build_report(run, scheduler=lambda ids: {})
    assert report["next"]["rule"] == "guard_other_host"
    assert f"resume --config CONFIG --profile {profile}" in report["next"]["why"]


def test_decision_rows_that_start_nothing_carry_no_execution_flags(tmp_path, release, profile, monkeypatch):
    run = tmp_path / "study/runs/one"
    attempt = start(run, release, monkeypatch, slurm(profile))
    finish_attempt(run, attempt, "succeeded")
    report = build_report(run)
    assert report["next"]["rule"] == "succeeded"
    assert "--profile" not in report["next"]["command"]
    report["config_drift"] = {"checked": True, "changed": True, "differences": ["assay"], "added_modules": []}
    changed = decide_next(report, "succeeded", "c.yaml")
    assert changed["rule"] == "config_changed"
    assert "--profile" not in changed["command"]  # a new run: the user decides how it runs


# pipeline.py side: the options reach the controller (foreground and --detach) and the record.


def pipeline_with(tmp_path, monkeypatch, run, release):
    cli = load_pipeline()
    ctx = SimpleNamespace(
        project=tmp_path,
        run=run,
        input_paths=set(),
        sample_rows={},
        work=lambda *parts: str(run / "work/tmp"),
        config={"modules": {"report": {"enabled": True}}},
        enabled=lambda name: True,
        needs_native_runtime=lambda: False,
    )
    monkeypatch.setattr(cli, "inspect_configuration", lambda source, args: (ctx, {"missing_paths": []}))
    monkeypatch.setattr(cli, "disk_errors", lambda ctx: [])
    monkeypatch.setattr(cli, "intake_errors", lambda ctx: [])
    monkeypatch.setattr(cli, "create_release", lambda repo, out: release)
    monkeypatch.setattr(cli, "freeze_configuration", lambda ctx: tmp_path / "frozen.yaml")
    monkeypatch.setattr(cli, "verify_profile", lambda profile, repo: False)
    monkeypatch.setattr(cli, "snakemake", lambda *args, **kwargs: ["snakemake"])
    calls = []
    monkeypatch.setattr(cli.subprocess, "call", lambda command, **options: calls.append(options) or 0)
    return cli, calls


def test_resume_hands_its_options_to_the_controller_which_records_them(
    tmp_path, release, profile, monkeypatch
):
    run = tmp_path / "run"
    first = start(run, release, monkeypatch, None, config={"modules": {"report": {"enabled": True}}})
    finish_attempt(run, first, "failed")
    cli, calls = pipeline_with(tmp_path, monkeypatch, run, release)
    prefix = tmp_path / "envs"
    argv = ["resume", "--config", str(tmp_path / "c.yaml"), "--profile", str(profile), "--cores", "4"]
    assert cli.main(argv + ["--conda-prefix", str(prefix)]) == 0
    handed = calls[-1]["env"][VARIABLE]
    assert json.loads(handed) == slurm(profile, cores=4, conda_prefix=str(prefix.resolve()))

    monkeypatch.setenv(VARIABLE, handed)  # what the controller started with that environment records
    attempt = begin_attempt(run, IDENTITY, {"modules": {"report": {"enabled": True}}}, release)
    record = json.loads((run / "provenance/attempts" / attempt / "record.json").read_text())
    assert record["execution"] == json.loads(handed)

    assert cli.main(["resume", "--config", str(tmp_path / "c.yaml")]) == 2  # guard held by that attempt
    interrupt(run)
    assert cli.main(["resume", "--config", str(tmp_path / "c.yaml")]) == 0
    assert json.loads(calls[-1]["env"][VARIABLE]) == LOCAL


def test_detached_controller_gets_the_same_options(tmp_path, release, profile, monkeypatch):
    run = tmp_path / "run"
    first = start(run, release, monkeypatch, None, config={"modules": {"report": {"enabled": True}}})
    finish_attempt(run, first, "failed")
    cli, _ = pipeline_with(tmp_path, monkeypatch, run, release)
    seen = []
    monkeypatch.setattr(cli, "start_detached", lambda command, run, config, **options: seen.append(options))
    monkeypatch.setattr(cli, "follow_instructions", lambda data: [])
    argv = ["resume", "--config", str(tmp_path / "c.yaml"), "--profile", str(profile), "--detach"]
    assert cli.main(argv) == 0
    assert json.loads(seen[0]["env"][VARIABLE]) == slurm(profile)


def test_start_detached_passes_the_environment_to_the_controller(tmp_path):
    seen = []

    class Process:
        pid = 4242

        def poll(self):
            return None

    def popen(command, **options):
        seen.append(options)
        return Process()

    env = {VARIABLE: json.dumps(LOCAL)}
    start_detached(["x"], tmp_path / "run", tmp_path / "c.yaml", popen=popen, sleep=lambda s: None, env=env)
    assert seen[0]["env"] == env
    assert seen[0]["stdin"] == subprocess.DEVNULL
