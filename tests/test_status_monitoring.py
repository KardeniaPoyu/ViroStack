"""The run-monitoring contract: versioned status JSON, the brief line, --watch and the support bundle.

The Snakemake logs in tests/fixtures/snakemake9_{running,keepgoing_oom,succeeded}.log were captured
from Snakemake 9.23.1 running a three-sample throwaway Snakefile (paths, host and user replaced).
Slurm lines are added from the message formats of snakemake-executor-plugin-slurm 2.7.1; they are
not captured from a real cluster.
"""

import importlib.util
import io
import json
import shutil
import re
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "workflow/scripts"))
from control.diagnostics import BUNDLE_FILES, HEADINGS, create_case
from control.failures import classify, locate_log, redact
from control.identity import begin_attempt, finish_attempt
from control.monitor import format_duration, watch
from control.progress import read_log
from control.release import create_release
from control.identity import IdentityError
from control.status import build_report, orphaned_jobs, recover_stale_guard
from control.status_schema import DOCS_PATH, EXIT_CLASSES, FIELDS, PHASES, SCHEMA, render_markdown, validate

FIXTURES = ROOT / "tests/fixtures"
RUNNING = FIXTURES / "snakemake9_running.log"
OOM = FIXTURES / "snakemake9_keepgoing_oom.log"
SUCCEEDED = FIXTURES / "snakemake9_succeeded.log"
IDENTITY = {"method": "a", "project_id": "study", "modules": {"qc": {}}}
BRIEF = re.compile(
    r"^[^:|]+: (?P<phase>[a-z_]+) \| (?:\d+/\d+ steps \([\d.]+%\)|steps unknown) \| running \d+ \| "
    r"failed \d+(?:: [^|]+)? \| elapsed \S+ \| eta (?:-|~\S+) \| NEXT: .+$"
)
SLURM_SUBMITTED = (
    "Job 6 has been submitted with SLURM jobid 4242 "
    "(log: /project/runs/one/.snakemake/slurm_logs/rule_trim/s3/4242.log)."
)
SLURM_ERROR = "\n".join(
    [
        "[Wed Nov 11 00:31:02 2026]",
        "Error in rule assemble:",
        "    message: SLURM-job '4243' failed, SLURM status is: 'FAILED'. Reason: Step 0: None."
        "For further error details see the cluster/cloud log and the log files of the involved rule(s).",
        "    jobid: 9",
        "    output: out/s9.merged",
        "    log: logs/assemble/s9.log, {run}/.snakemake/slurm_logs/rule_assemble/s9/4243.log"
        " (check log file(s) for error details)",
        "    external_jobid: 4243",
        "",
    ]
)
NO_SCHEDULER = lambda ids: {}  # noqa: E731


@pytest.fixture
def release(tmp_path):
    repo = tmp_path / "repo"
    (repo / "workflow/scripts").mkdir(parents=True)
    (repo / "workflow/Snakefile").write_text("# fixture\n")
    (repo / "scripts").mkdir()
    (repo / "scripts/pipeline.py").write_text("# fixture\n")
    (repo / "config/modules").mkdir(parents=True)
    (repo / "config/modules/qc.yaml").write_text("min_length_bp: 50\nqualified_quality_phred: 20\n")
    return create_release(repo, tmp_path / "releases")


def effective(project, min_length=50):
    return {
        "project": {"id": "study", "root": str(project)},
        "assay": "metagenome",
        "samples": str(project / "samples.tsv"),
        "databases": {"checkv": {"path": "/private/db/checkv-secret-path", "version": "1.5"}},
        "modules": {
            "qc": {
                "enabled": True,
                "parameters": {"min_length_bp": min_length, "qualified_quality_phred": 20},
            }
        },
    }


def start(run, release, config=None):
    return begin_attempt(run, IDENTITY, config or effective(run.parent.parent), release)


def write_log(run, source, extra=""):
    log_dir = run / ".snakemake/log"
    log_dir.mkdir(parents=True, exist_ok=True)
    path = log_dir / "2026-11-11T003011.000000.snakemake.log"
    path.write_text(source.read_text() + extra.format(run=run))
    return path


def write_tool_log(run, relative, text):
    path = run / relative
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)


def report_of(run, **kwargs):
    report = build_report(run, scheduler=kwargs.pop("scheduler", NO_SCHEDULER), **kwargs)
    assert validate(report) == [], validate(report)
    assert BRIEF.match(report["brief"]), report["brief"]
    return report


def oom_run(tmp_path, release, finish=None):
    run = tmp_path / "proj/runs/one"
    attempt = start(run, release)
    write_log(run, OOM)
    write_tool_log(run, "logs/assemble/s2.log", "assembling s2\nstd::bad_alloc\nKilled: out of memory\n")
    if finish:
        finish_attempt(run, attempt, finish)
    return run


def test_running_progress_comes_from_snakemakes_own_lines(tmp_path, release):
    run = tmp_path / "proj/runs/one"
    start(run, release)
    write_log(run, RUNNING)
    report = report_of(run)
    assert report["schema"] == SCHEMA
    assert report["phase"] == "running"
    progress = report["progress"]
    assert (progress["source"], progress["done"], progress["total"], progress["percent"]) == (
        "snakemake_log",
        2,
        7,
        28.6,
    )
    assert progress["by_rule"] == [
        {"rule": "trim", "done": 1, "total": 3},
        {"rule": "assemble", "done": 1, "total": 3},
        {"rule": "all", "done": 0, "total": 1},
    ]
    assert report["running_jobs"]["count"] == 1
    job = report["running_jobs"]["jobs"][0]
    assert (job["rule"], job["jobid"], job["wildcards"]) == ("trim", "6", {"s": "s3"})
    assert job["since"] == "Wed Nov 11 00:30:17 2026"
    assert report["timing"]["elapsed_seconds"] >= 0
    assert report["timing"]["eta_basis"].startswith("linear estimate")
    assert report["brief"].startswith("one: running | 2/7 steps (28.6%) | running 1 | failed 0 |")
    assert report["brief"].endswith("| NEXT: wait")


def test_failing_run_classifies_out_of_memory_from_the_tool_log(tmp_path, release):
    run = oom_run(tmp_path, release)
    report = report_of(run)
    assert report["phase"] == "failing"
    assert report["next"]["rule"] == "failing"
    [job] = report["failed_jobs"]
    assert (job["rule"], job["wildcards"], job["exit_class"]) == ("assemble", {"s": "s2"}, "oom")
    assert job["exit_evidence"] == "std::bad_alloc"
    assert "mem_mb for rule assemble" in job["hint"]
    assert job["log_tails"]["logs/assemble/s2.log"][-1] == "Killed: out of memory"
    assert "| failed 1: assemble s=s2 (oom) |" in report["brief"]
    assert report["progress"]["done"] == 5


def test_failed_run_has_no_eta_and_no_running_jobs(tmp_path, release):
    run = oom_run(tmp_path, release, finish="failed")
    report = report_of(run)
    assert report["phase"] == "failed"
    assert report["running_jobs"] == {"count": 0, "listed": 0, "jobs": []}
    assert report["timing"]["eta_seconds"] is None
    assert report["timing"]["ended"] is not None
    assert "| eta - |" in report["brief"]
    assert report["brief"].endswith("resume --config CONFIG")


def test_succeeded_run_is_complete(tmp_path, release):
    run = tmp_path / "proj/runs/one"
    attempt = start(run, release)
    write_log(run, SUCCEEDED)
    finish_attempt(run, attempt, "succeeded")
    report = report_of(run)
    assert report["phase"] == "succeeded"
    assert (report["progress"]["done"], report["progress"]["total"], report["progress"]["percent"]) == (
        7,
        7,
        100.0,
    )
    assert all(item["done"] == item["total"] for item in report["progress"]["by_rule"])
    assert report["failed_jobs"] == []


def test_unknown_progress_without_a_snakemake_log(tmp_path, release):
    run = tmp_path / "proj/runs/one"
    start(run, release)
    report = report_of(run)
    assert report["progress"]["source"] == "none"
    assert report["progress"]["total"] is None
    assert "| steps unknown |" in report["brief"]
    fresh = tmp_path / "fresh"
    fresh.mkdir()
    assert report_of(fresh)["phase"] == "not_started"


def test_slurm_ids_states_and_logs_reach_the_report(tmp_path, release):
    run = tmp_path / "proj/runs/one"
    start(run, release)
    write_log(run, RUNNING, extra=SLURM_SUBMITTED + "\n" + SLURM_ERROR)
    write_tool_log(run, ".snakemake/slurm_logs/rule_assemble/s9/4243.log", "slurmstepd: error: task 0\n")
    asked = []

    def sacct(ids):
        asked.append(ids)
        return {"4243": "OUT_OF_MEMORY"}

    report = report_of(run, scheduler=sacct)
    assert asked == [["4243"]]
    running = report["running_jobs"]["jobs"][0]
    assert running["scheduler_job_id"] == "4242"
    assert running["scheduler_log"].endswith("rule_trim/s3/4242.log")
    [job] = report["failed_jobs"]
    assert (job["scheduler_job_id"], job["scheduler_state"]) == ("4243", "OUT_OF_MEMORY")
    assert (job["exit_class"], job["exit_evidence"]) == ("oom", "scheduler state OUT_OF_MEMORY")
    slurm_log = str(run / ".snakemake/slurm_logs/rule_assemble/s9/4243.log")
    assert job["log_tails"][slurm_log] == ["slurmstepd: error: task 0"]
    without_sacct = report_of(run)["failed_jobs"][0]
    assert (without_sacct["scheduler_state"], without_sacct["exit_class"]) == ("FAILED", "tool_error")


@pytest.mark.parametrize(
    ("relative_log", "message", "scheduler_state", "exit_class", "evidence"),
    [
        (
            "logs/scheduler/4244.log",
            "Unsafe watchdog threshold/interval",
            "FAILED",
            "scheduler_config",
            "Unsafe watchdog threshold/interval",
        ),
        (
            "logs/scheduler/4244.log",
            "Invalid watchdog threshold/interval",
            "FAILED",
            "scheduler_config",
            "Invalid watchdog threshold/interval",
        ),
        (
            "logs/qc/S1/fastp.log",
            "Unsafe watchdog threshold/interval",
            "FAILED",
            "tool_error",
            "Unsafe watchdog threshold/interval",
        ),
        (
            "logs/scheduler/4244.log",
            "Unsafe watchdog threshold/interval",
            "OUT_OF_MEMORY",
            "oom",
            "scheduler state OUT_OF_MEMORY",
        ),
    ],
)
def test_generic_slurm_watchdog_failure(
    tmp_path, release, relative_log, message, scheduler_state, exit_class, evidence
):
    run = tmp_path / "proj/runs/one"
    attempt = start(run, release)
    write_log(
        run,
        RUNNING,
        extra=(
            "\nrule qc_reads:\n    jobid: 1\n    wildcards: sample=S1\n"
            "Submitted job 1 with external jobid '4244'.\n"
            "Error in rule qc_reads:\n    jobid: 1\n    log: logs/qc/S1/fastp.log\n"
        ),
    )
    write_tool_log(run, relative_log, message + "\n")
    finish_attempt(run, attempt, "failed")

    report = report_of(run, scheduler=lambda ids: {"4244": scheduler_state})
    [job] = report["failed_jobs"]
    assert (job["scheduler_job_id"], job["scheduler_state"]) == ("4244", scheduler_state)
    assert (job["exit_class"], job["exit_evidence"]) == (exit_class, evidence)
    if exit_class == "scheduler_config":
        assert "VIROME_THREAD_WARN" in job["hint"] and "resume the same run" in job["hint"]
        assert report["next"]["rule"] == "failed"
        assert " resume " in report["next"]["command"]


@pytest.mark.parametrize(
    ("state", "phase", "rule"),
    [
        ("RUNNING", "running", "running"),
        ("COMPLETED", "interrupted", "stale_guard"),
        (None, "unknown", "guard_other_host"),
    ],
)
def test_controller_on_another_node_is_judged_by_its_slurm_job(tmp_path, release, state, phase, rule):
    run = tmp_path / "proj/runs/one"
    start(run, release)
    owner_path = run / ".writer/owner.json"
    owner = json.loads(owner_path.read_text())
    owner_path.write_text(json.dumps({**owner, "hostname": "compute-17", "slurm_job_id": "777"}))
    report = report_of(run, scheduler=lambda ids: {"777": state} if state else {})
    assert (report["phase"], report["next"]["rule"]) == (phase, rule)
    assert report["guard"]["scheduler_state"] == state


@pytest.mark.parametrize(
    ("lines", "state", "expected"),
    [
        (["slurmstepd: error: *** JOB 5 ON n1 CANCELLED AT 2026 DUE TO TIME LIMIT ***"], None, "timeout"),
        (["OSError: [Errno 28] No space left on device"], None, "disk"),
        (["Traceback (most recent call last):", "KeyError: 'sample'"], None, "tool_error"),
        ([], None, "unknown"),
        (["anything"], "NODE_FAIL", "node_failure"),
        (["anything"], "PREEMPTED", "cancelled"),
        (["anything"], "TIMEOUT", "timeout"),
    ],
)
def test_exit_classes(lines, state, expected):
    job = {"message": None, "scheduler_state": state, "log_tails": {"log": lines, "missing": None}}
    assert classify(job)[0] == expected
    assert expected in EXIT_CLASSES


def test_redaction_masks_credentials():
    assert redact("export API_KEY=abc123 and more") == "export API_KEY=<redacted> and more"
    assert redact('password: "hunter2"') == "password: <redacted>"
    assert "AKIA" not in redact("key AKIAABCDEFGHIJKLMNOP used")
    assert redact("assembling s2") == "assembling s2"


def test_read_log_handles_old_style_finished_lines(tmp_path):
    log = tmp_path / "x.snakemake.log"
    text = RUNNING.read_text().replace("Finished jobid: 2 (Rule: trim)", "Finished job 2.")
    log.write_text(text)
    progress, running, _ = read_log(log)
    assert progress["by_rule"][0] == {"rule": "trim", "done": 1, "total": 3}
    assert running["count"] == 1


def test_format_duration():
    assert [format_duration(x) for x in (None, 40, 420, 7500, 3 * 86400 + 4 * 3600)] == [
        "-",
        "40s",
        "7m",
        "2h05m",
        "3d04h",
    ]


def test_validator_rejects_drift(tmp_path, release):
    run = oom_run(tmp_path, release)
    report = report_of(run)
    assert validate({**report, "extra": 1}) == ["extra: not in the contract"]
    assert validate({**report, "phase": "stale_guard"})[0].startswith("phase: 'stale_guard' is not one of")
    broken = json.loads(json.dumps(report))
    del broken["progress"]["done"]
    assert validate(broken) == ["progress.done: missing"]


def test_schema_doc_is_generated_from_the_contract():
    text = (ROOT / DOCS_PATH).read_text()
    assert text == render_markdown()
    for path, *_ in FIELDS:
        assert f"| `{path}` |" in text
    for phase in PHASES:
        assert f"| `{phase}` |" in text


def load_pipeline():
    spec = importlib.util.spec_from_file_location("pipeline_monitor", ROOT / "scripts/pipeline.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_cli_brief_is_one_line_and_json_validates(tmp_path, release, capsys):
    cli = load_pipeline()
    run = oom_run(tmp_path, release)
    assert cli.main(["status", "--run", str(run), "--brief"]) == 0
    brief = capsys.readouterr().out
    assert brief.count("\n") == 1 and BRIEF.match(brief.strip())
    assert cli.main(["status", "--run", str(run), "--json"]) == 0
    report = json.loads(capsys.readouterr().out)
    assert validate(report) == []
    assert report["brief"].split(" | elapsed")[0] == brief.split(" | elapsed")[0]
    with pytest.raises(SystemExit):
        cli.main(["status", "--run", str(run), "--watch", "--interval", "1"])
    with pytest.raises(SystemExit):
        cli.main(["status", "--run", str(run), "--json", "--brief"])


class Pipe(io.StringIO):
    def isatty(self):
        return False


def test_watch_prints_changes_and_stops_when_the_run_ends(tmp_path, release):
    run = tmp_path / "proj/runs/one"
    attempt = start(run, release)
    write_log(run, RUNNING)
    ticks = []

    def sleep(seconds):
        ticks.append(seconds)
        if len(ticks) == 2:
            write_log(run, SUCCEEDED)
            finish_attempt(run, attempt, "succeeded")

    out = Pipe()
    code = watch(
        lambda: build_report(run, scheduler=NO_SCHEDULER), 30, out=out, sleep=sleep, clock=lambda: "T"
    )
    lines = out.getvalue().splitlines()
    assert code == 0 and ticks == [30, 30]
    assert len(lines) == 3, lines  # the unchanged second tick prints nothing
    assert lines[0].startswith("T one: running | 2/7 steps")
    assert lines[1].startswith("T one: succeeded | 7/7 steps")
    assert lines[2].startswith("Stopped watching: phase succeeded.")


def test_watch_returns_1_for_a_failed_run(tmp_path, release):
    run = oom_run(tmp_path, release, finish="failed")
    out = Pipe()
    assert watch(lambda: build_report(run, scheduler=NO_SCHEDULER), 30, out=out, sleep=None) == 1


def test_support_bundle_layout_content_and_exclusions(tmp_path, release, monkeypatch):
    monkeypatch.setenv("VIROME_TEST_SECRET_VALUE", "do-not-export-7f3a")
    project = tmp_path / "proj"
    run = project / "runs/one"
    attempt = start(run, release, effective(project, min_length=70))
    write_log(run, OOM)
    write_tool_log(run, "logs/assemble/s2.log", "using token=abc123SECRET\nstd::bad_alloc\n")
    (project / "reads_R1.fastq").write_text("@read-secret-sequence\nACGT\n+\nIIII\n")
    finish_attempt(run, attempt, "failed")
    case = create_case(None, run, "case-001", scheduler=NO_SCHEDULER)
    assert case == project / "support/case-001"
    assert sorted(path.name for path in case.iterdir()) == sorted(BUNDLE_FILES)
    summary = (case / "summary.md").read_text()
    assert [line for line in summary.splitlines() if line.startswith("## ")] == list(HEADINGS)
    status = json.loads((case / "status.json").read_text())
    assert validate(status) == [] and status["phase"] == "failed"
    assert status["failed_jobs"][0]["exit_class"] == "oom"
    differences = json.loads((case / "config-diff.json").read_text())
    assert differences["changed_settings"] == [
        {"module": "qc", "setting": "min_length_bp", "default": 50, "run": 70}
    ]
    assert differences["databases"] == {"checkv": "1.5"}
    environment = json.loads((case / "environment.json").read_text())
    assert environment["release"]["state"] == "verified" and environment["release"]["release_id"]
    assert environment["snakemake_version"] == "9.23.1"
    tail = (case / "snakemake-log-tail.txt").read_text().splitlines()
    assert 0 < len(tail) <= 100
    everything = "\n".join(path.read_text() for path in case.iterdir())
    for forbidden in (
        "abc123SECRET",
        "do-not-export-7f3a",
        "read-secret-sequence",
        "/private/db/checkv-secret-path",
        "samples.tsv",
    ):
        assert forbidden not in everything, forbidden
    assert "token=<redacted>" in everything
    assert "| failed 1: assemble s=s2 (oom) |" in summary
    with pytest.raises(Exception, match="already exists"):
        create_case(project, run, "case-001", scheduler=NO_SCHEDULER)


def test_diagnose_cli_defaults_project_and_case(tmp_path, release, capsys):
    cli = load_pipeline()
    run = oom_run(tmp_path, release, finish="failed")
    assert cli.main(["diagnose", "--run", str(run)]) == 0
    out = capsys.readouterr().out.splitlines()
    case = Path(out[0])
    assert case.parent == tmp_path / "proj/support" and case.name.startswith("case-")
    assert (case / "summary.md").is_file()


def test_research_data_is_never_tailed(tmp_path):
    run = tmp_path / "run"
    write_tool_log(run, "logs/trim/s1.fastq.gz", "@read\nACGT\n")
    write_tool_log(run, "logs/trim/s1.log", "fine\n")
    assert locate_log(run, "logs/trim/s1.fastq.gz", None) is None
    assert locate_log(run, "logs/trim/s1.log", None) == (run / "logs/trim/s1.log").resolve()


def other_node_owner(run, job="777"):
    owner_path = run / ".writer/owner.json"
    owner = json.loads(owner_path.read_text())
    owner_path.write_text(json.dumps({**owner, "hostname": "compute-17", "slurm_job_id": job}))


@pytest.mark.parametrize("state", ["COMPLETED", "TIMEOUT", "CANCELLED"])
def test_resume_recovers_a_controller_whose_slurm_job_ended_on_another_node(tmp_path, release, state):
    run = tmp_path / "proj/runs/one"
    start(run, release)
    other_node_owner(run)
    event = recover_stale_guard(run, scheduler=lambda ids: {"777": state})
    assert event is not None and not (run / ".writer").exists()
    assert f"777 on another host is {state}" in json.loads(event.read_text())["criterion"]


@pytest.mark.parametrize("answer", [{"777": "RUNNING"}, {}])
def test_active_or_unknown_controller_on_another_node_is_kept(tmp_path, release, answer):
    run = tmp_path / "proj/runs/one"
    start(run, release)
    other_node_owner(run)
    with pytest.raises(IdentityError) as error:
        recover_stale_guard(run, scheduler=lambda ids: answer)
    assert error.value.code == "IDN005" and (run / ".writer").exists()


def test_jobs_left_running_by_a_killed_controller_are_reported(tmp_path, release):
    run = tmp_path / "proj/runs/one"
    start(run, release)
    write_log(run, RUNNING, extra=SLURM_SUBMITTED + "\n")
    assert orphaned_jobs(run, scheduler=lambda ids: {"4242": "RUNNING"}) == (
        [],
        [],
    )  # still held: not interrupted
    shutil.rmtree(run / ".writer")
    assert orphaned_jobs(run, scheduler=lambda ids: {"4242": "RUNNING"}) == (["4242"], [])
    assert orphaned_jobs(run, scheduler=lambda ids: {"4242": "COMPLETED"}) == ([], [])
    assert orphaned_jobs(run, scheduler=NO_SCHEDULER) == ([], ["4242"])
