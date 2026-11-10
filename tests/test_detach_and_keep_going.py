"""run --detach (B8), keep-going visibility (B9a) and --rehearse (B9b), tested with fakes."""

import gzip
import json
import subprocess
import sys
from pathlib import Path

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "workflow/scripts"))
from control.config import ConfigError, load_context
from control.detach import controller_files, follow_instructions, read_controller, start_detached
from control.keepgoing import WARNING, keep_going_requested, profile_keeps_going
from control.rehearse import build_rehearsal, describe, subsample_fastq
from control.status import build_report, render_text
from test_status import IDENTITY, release, start, write_failure_log  # noqa: F401


class FakeProcess:
    def __init__(self, pid=4242, exited=None):
        self.pid = pid
        self.exited = exited

    def poll(self):
        return self.exited


class FakePopen:
    def __init__(self, exited=None):
        self.calls = []
        self.exited = exited

    def __call__(self, command, **options):
        self.calls.append((command, options))
        return FakeProcess(exited=self.exited)


def no_sleep(_seconds):
    return None


def test_detach_starts_new_session_with_log_and_record(tmp_path):
    run = tmp_path / "run"
    popen = FakePopen()
    data = start_detached(["snakemake", "--x"], run, tmp_path / "c.yaml", popen=popen, sleep=no_sleep)
    command, options = popen.calls[0]
    assert command == ["snakemake", "--x"]
    assert options["start_new_session"] is True
    assert options["stdin"] == subprocess.DEVNULL
    assert options["stderr"] == subprocess.STDOUT
    log, record = controller_files(run)
    assert log.parent == run / ".snakemake/controller"
    assert log.is_file()
    assert json.loads(record.read_text())["pid"] == 4242
    assert data["pid"] == 4242
    assert read_controller(run)["log"] == str(log)


def test_detach_message_says_how_to_follow(tmp_path):
    data = start_detached(["x"], tmp_path / "run", tmp_path / "c.yaml", popen=FakePopen(), sleep=no_sleep)
    text = "\n".join(follow_instructions(data))
    assert "--watch" in text and "--brief" in text
    assert "tail -f" not in text  # one way to follow a run: status
    assert "controller.log" in text
    assert "pid 4242" in text


def test_detach_refuses_when_a_guard_is_held(tmp_path, release):  # noqa: F811
    run = tmp_path / "run"
    start(run, release)
    popen = FakePopen()
    with pytest.raises(ConfigError) as caught:
        start_detached(["x"], run, tmp_path / "c.yaml", popen=popen, sleep=no_sleep)
    assert caught.value.code == "RUN005"
    assert popen.calls == []


def test_detached_controller_that_dies_at_once_is_reported_with_log_tail(tmp_path):
    run = tmp_path / "run"
    log, _ = controller_files(run)
    log.parent.mkdir(parents=True)
    log.write_text("Error: missing profile\n")
    with pytest.raises(ConfigError) as caught:
        start_detached(["x"], run, tmp_path / "c.yaml", popen=FakePopen(exited=1), sleep=no_sleep)
    assert caught.value.code == "RUN006"
    assert "missing profile" in str(caught.value)


def test_detach_leaves_run_directory_ownable(tmp_path, release):  # noqa: F811
    run = tmp_path / "run"
    start_detached(["x"], run, tmp_path / "c.yaml", popen=FakePopen(), sleep=no_sleep)
    start(run, release)  # begin_attempt must not see the controller log as foreign files


def test_pipeline_exposes_new_flags():
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
    import pipeline  # noqa: F401

    parser_flags = {}
    import argparse

    original = argparse.ArgumentParser.parse_args
    holder = {}

    def capture(self, args=None, namespace=None):
        holder["parser"] = self
        raise SystemExit(0)

    argparse.ArgumentParser.parse_args = capture
    try:
        pipeline.main([])
    except SystemExit:
        pass
    finally:
        argparse.ArgumentParser.parse_args = original
    sub = next(a for a in holder["parser"]._actions if isinstance(a, argparse._SubParsersAction))
    for name, expected in {
        "run": {"--detach", "--keep-going", "--rehearse", "--rehearse-pairs"},
        "resume": {"--detach", "--keep-going"},
    }.items():
        parser_flags[name] = {f for a in sub.choices[name]._actions for f in a.option_strings}
        assert expected <= parser_flags[name]
    assert "--detach" not in {f for a in sub.choices["plan"]._actions for f in a.option_strings}


def test_keep_going_from_flag_or_profile(tmp_path):
    profile = tmp_path / "profile"
    profile.mkdir()
    (profile / "config.yaml").write_text(yaml.safe_dump({"keep-going": True, "jobs": 4}))
    assert profile_keeps_going(profile)
    assert keep_going_requested(False, profile)
    assert keep_going_requested(True, None)
    (profile / "config.yaml").write_text(yaml.safe_dump({"jobs": 4}))
    assert not profile_keeps_going(profile)
    assert not keep_going_requested(False, None)
    assert "failing" in WARNING


def test_status_reports_failing_when_a_job_failed_but_controller_lives(tmp_path, release):  # noqa: F811
    run = tmp_path / "run"
    start(run, release)
    write_failure_log(run)
    report = build_report(run)
    assert report["phase"] == "failing"
    assert report["next"]["rule"] == "failing"
    assert "already failed" in report["next"]["why"]
    assert render_text(report).splitlines()[-1].startswith("NEXT: ")


def test_status_still_running_without_failures(tmp_path, release):  # noqa: F811
    run = tmp_path / "run"
    start(run, release)
    assert build_report(run)["phase"] == "running"


def test_status_shows_detached_controller(tmp_path, release):  # noqa: F811
    run = tmp_path / "run"
    start_detached(["x"], run, tmp_path / "c.yaml", popen=FakePopen(), sleep=no_sleep)
    report = build_report(run)
    assert report["controller"]["pid"] == 4242
    assert "Detached controller: pid 4242" in render_text(report)


def make_project(tmp_path, reads=4):
    base = tmp_path / "proj"
    (base / "configs").mkdir(parents=True)
    for mate in (1, 2):
        with gzip.open(base / f"S1_{mate}.fastq.gz", "wt") as handle:
            for index in range(reads):
                handle.write(f"@r{index}/{mate}\nACGT\n+\nIIII\n")
    (base / "samples.tsv").write_text("sample\tread1\tread2\tcontigs\nS1\tS1_1.fastq.gz\tS1_2.fastq.gz\t\n")
    (base / "databases.yaml").write_text(yaml.safe_dump({"checkv": {"path": "db", "version": "v1"}}))
    (base / "db").mkdir()
    config = {
        "schema_version": 1,
        "project": {"id": "p", "root": ".."},
        "assay": "metagenome",
        "samples": "samples.tsv",
        "databases": "../databases.yaml",
        "run": {"directory": "runs/real"},
        "modules": {"qc": {"enabled": True}},
    }
    path = base / "configs/config.yaml"
    path.write_text(yaml.safe_dump(config))
    return base, path


def test_rehearsal_subsamples_reads_into_separate_area(tmp_path):
    base, path = make_project(tmp_path, reads=10)
    ctx = load_context(path, ROOT)
    info = build_rehearsal(ctx, ROOT, pairs=3, stamp="T1")
    assert info["reads"] == {"S1": 3}
    assert info["area"] == base / ".workflow/rehearsal/real-T1"
    with gzip.open(info["area"] / "reads/S1_read1.fastq.gz", "rt") as handle:
        assert handle.read().count("\n") == 12
    assert not (base / "runs").exists()  # the real run directory is never created
    rehearsal = load_context(info["config"], ROOT)
    assert rehearsal.run == info["area"] / "run"
    assert rehearsal.enabled("qc")
    assert rehearsal.samples == ["S1"]
    assert rehearsal.sample_rows["S1"]["read1"].startswith(str(info["area"]))
    assert rehearsal.databases["checkv"]["version"] == "v1"
    assert "real run directory" in "\n".join(describe(info, ctx.run))


def test_rehearsal_needs_reads_and_refuses_non_fastq(tmp_path):
    base, path = make_project(tmp_path)
    (base / "samples.tsv").write_text("sample\tread1\tread2\tcontigs\nS1\t\t\tc.fa\n")
    (base / "c.fa").write_text(">c\nACGT\n")
    with pytest.raises(ConfigError) as caught:
        build_rehearsal(load_context(path, ROOT), ROOT, stamp="T2")
    assert caught.value.code == "RUN007"
    bad = tmp_path / "bad.fastq"
    bad.write_text(">not fastq\nACGT\n")
    with pytest.raises(ConfigError) as again:
        subsample_fastq(bad, tmp_path / "out.gz", 5)
    assert again.value.code == "RUN007"


def test_rehearse_command_forwards_to_a_run_on_the_rehearsal_config(tmp_path, monkeypatch, capsys):
    base, path = make_project(tmp_path, reads=5)
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
    import pipeline

    seen = []
    real_main = pipeline.main

    def fake_main(argv=None):
        if argv and argv[0] == "run" and "--rehearse" not in argv:
            seen.append(argv)
            return 0
        return real_main(argv)

    monkeypatch.setattr(pipeline, "main", fake_main)
    code = real_main(
        ["run", "--config", str(path), "--rehearse", "--rehearse-pairs", "2", "--cores", "3", "--keep-going"]
    )
    assert code == 0
    forwarded = seen[0]
    assert "--rehearse" not in forwarded
    assert forwarded[forwarded.index("--cores") + 1] == "3"
    assert "--keep-going" in forwarded
    assert ".workflow/rehearsal/" in forwarded[forwarded.index("--config") + 1]
    assert "REHEARSAL" in capsys.readouterr().out
    assert not (base / "runs").exists()
