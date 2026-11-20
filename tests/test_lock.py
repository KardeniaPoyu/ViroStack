"""Project lock (PROJECT/virostack.lock): a locked project runs its locked release, not the checkout.

The acceptance test works on a temporary git clone of this checkout (its working tree, so uncommitted
changes under test are included): lock at commit X, commit a changed module default, then check that
`plan` and `run` from the clone use release X, that a deleted release is rebuilt with the same id,
that a dirty checkout cannot write a lock, and that `upgrade` lists the changed default.
"""

import json
import os
import shutil
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow/scripts"))
from control import lock  # noqa: E402
from control.errors import REGISTRY  # noqa: E402
from control.identity import IdentityError  # noqa: E402
from control.release import create_release, verify_release  # noqa: E402

GIT = ["git", "-c", "user.name=test", "-c", "user.email=test@example.invalid", "-c", "commit.gpgsign=false"]


def load_pipeline():
    import importlib.util

    spec = importlib.util.spec_from_file_location("pipeline_lock", ROOT / "scripts/pipeline.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def write_lock(project: Path, release_id: str = "a" * 64, commit: str | None = None) -> Path:
    project.mkdir(parents=True, exist_ok=True)
    return lock.write_lock(project, lock.new_lock(release_id, commit))


def fake_release(project: Path, release_id: str) -> Path:
    release = project / ".workflow/releases" / release_id
    (release / "scripts").mkdir(parents=True)
    (release / "release.json").write_text(json.dumps({"release_id": release_id}))
    return release


# Small parts


@pytest.fixture(autouse=True)
def no_dispatch_guard(monkeypatch):
    """Start without the dispatch guard and remove it afterwards.

    dispatch() sets it in os.environ itself; monkeypatch only restores what it recorded, and deleting
    an absent variable records nothing, so the guard leaked into later tests (their pipeline.py
    subprocesses then refused with LCK005).
    """
    monkeypatch.setenv(lock.GUARD, "")
    monkeypatch.delenv(lock.GUARD)


def test_config_argument_forms():
    assert lock.config_argument(["plan", "--config", "a.yaml"]) == "a.yaml"
    assert lock.config_argument(["plan", "--config=b.yaml"]) == "b.yaml"
    assert lock.config_argument(["run", "--conf", "c.yaml", "--cores", "2"]) == "c.yaml"
    assert lock.config_argument(["run", "--cores", "2", "--", "--config", "x"]) is None
    assert lock.config_argument(["run", "--conda-prefix", "p"]) is None


def test_lock_is_found_by_walking_up_from_the_configuration(tmp_path):
    config = tmp_path / "project/configs/one/config.yaml"
    config.parent.mkdir(parents=True)
    config.write_text("{}")
    assert lock.find_lock(config) is None
    path = write_lock(tmp_path / "project")
    assert lock.find_lock(config) == path.resolve()


@pytest.mark.parametrize(
    "text",
    [
        "not json",
        "[]",
        '{"schema_version": 2}',
        json.dumps({**dict.fromkeys(lock.FIELDS), "schema_version": 1}),
    ],
)
def test_malformed_lock_is_refused(tmp_path, text):
    path = tmp_path / lock.LOCK_NAME
    path.write_text(text)
    with pytest.raises(IdentityError) as refused:
        lock.read_lock(path)
    assert refused.value.code == "LCK001"


def test_new_lock_has_every_field_and_reads_back(tmp_path):
    path = write_lock(tmp_path, "b" * 64, "c" * 40)
    data = lock.read_lock(path)
    assert set(data) == set(lock.FIELDS) and data["upgrades"] == [] and data["git_commit"] == "c" * 40
    assert "config" not in json.dumps(data)  # no configuration is stored in the lock


def test_codes_are_registered():
    assert {f"LCK{n:03d}" for n in range(1, 11)} <= set(REGISTRY)


# Dispatch


@pytest.fixture
def locked_project(tmp_path):
    project = tmp_path / "project"
    config = project / "configs/one/config.yaml"
    config.parent.mkdir(parents=True)
    config.write_text("{}")
    release = fake_release(project, "d" * 64)
    path = write_lock(project, "d" * 64)
    return SimpleNamespace(project=project, config=config, release=release, lock=path)


def test_checkout_hands_a_locked_command_to_the_locked_release(locked_project, tmp_path, monkeypatch, capsys):
    checkout = tmp_path / "checkout"
    checkout.mkdir()
    calls = []
    argv = ["plan", "--config", str(locked_project.config)]
    lock.dispatch(checkout, argv, executable="/py", execv=lambda *a: calls.append(a))
    assert calls == [("/py", ["/py", str(locked_project.release.resolve() / "scripts/pipeline.py"), *argv])]
    assert os.environ[lock.GUARD] == "d" * 64
    assert "running release dddddddddddd" in capsys.readouterr().err


@pytest.mark.parametrize("command", ["status", "methods", "diagnose", "lock", "upgrade", "init"])
def test_commands_that_read_records_are_not_dispatched(locked_project, tmp_path, command):
    calls = []
    lock.dispatch(
        tmp_path, [command, "--config", str(locked_project.config)], execv=lambda *a: calls.append(a)
    )
    assert calls == []


def test_the_locked_release_runs_itself_and_another_release_runs_with_a_notice(
    locked_project, tmp_path, capsys
):
    calls = []
    argv = ["resume", "--config", str(locked_project.config)]
    assert lock.dispatch(locked_project.release, argv, execv=lambda *a: calls.append(a))
    other = fake_release(tmp_path / "elsewhere", "e" * 64)
    assert lock.dispatch(other, argv, execv=lambda *a: calls.append(a))
    assert calls == [] and "NOTICE: running the frozen release eeeeeeeeeeee" in capsys.readouterr().err


def test_a_second_hand_over_is_a_loop(locked_project, tmp_path, monkeypatch):
    monkeypatch.setenv(lock.GUARD, "d" * 64)
    with pytest.raises(IdentityError) as refused:
        lock.dispatch(tmp_path, ["run", "--config", str(locked_project.config)], execv=lambda *a: None)
    assert refused.value.code == "LCK005"


def test_missing_release_without_a_commit_cannot_be_rebuilt(tmp_path, monkeypatch):
    monkeypatch.delenv(lock.GUARD, raising=False)
    project = tmp_path / "project"
    write_lock(project, "f" * 64, commit=None)
    with pytest.raises(IdentityError) as refused:
        lock.dispatch(tmp_path, ["check", "--config", str(project / "c.yaml")], execv=lambda *a: None)
    assert refused.value.code == "LCK003"


def test_snakemake_version_mismatch_warns(locked_project, monkeypatch, capsys):
    data = json.loads(locked_project.lock.read_text())
    locked_project.lock.write_text(json.dumps({**data, "snakemake_version": "0.0.1"}))
    monkeypatch.setattr(lock, "snakemake_version", lambda: "9.23.1")
    lock.dispatch(locked_project.release, ["plan", "--config", str(locked_project.config)])
    assert "WARNING: Snakemake 9.23.1 is running" in capsys.readouterr().err


def test_unknown_flag_after_hand_over_names_the_lock(monkeypatch, capsys):
    monkeypatch.setenv(lock.GUARD, "d" * 64)
    with pytest.raises(SystemExit):
        load_pipeline().main(["plan", "--config", "c.yaml", "--flag-from-the-future"])
    err = capsys.readouterr().err
    assert "locked to release dddddddddddd" in err and "upgrade --config" in err


# Projects without a lock (D1, D2)


def test_history_is_a_release_or_a_run_record(tmp_path):
    assert not lock.has_history(tmp_path)
    (tmp_path / "runs/one/provenance").mkdir(parents=True)
    (tmp_path / "runs/one/provenance/run.json").write_text("{}")
    assert lock.has_history(tmp_path)
    assert lock.has_history(fake_release(tmp_path / "other", "a" * 64).parents[2])


def test_first_run_writes_a_lock_and_other_commands_print_a_notice(tmp_path, monkeypatch, capsys):
    pipeline = load_pipeline()
    project = tmp_path / "project"
    source = project / "configs/one/config.yaml"
    source.parent.mkdir(parents=True)
    ctx = SimpleNamespace(project=project, run=project / "runs/one")
    monkeypatch.setattr(pipeline.project_lock, "checkout_problem", lambda repo: None)
    assert pipeline.unlocked_project("run", ctx, source) is True
    assert pipeline.unlocked_project("plan", ctx, source) is False
    assert "NOTICE: no project lock" in capsys.readouterr().err
    assert pipeline.unlocked_project("resume", ctx, source) is False
    assert capsys.readouterr().err == ""  # a resumed run is tied to its code by its identity
    monkeypatch.setattr(pipeline.project_lock, "checkout_problem", lambda repo: "dirty")
    assert pipeline.unlocked_project("run", ctx, source) is False
    assert "Not written now: dirty." in capsys.readouterr().err
    (project / "runs/one/provenance").mkdir(parents=True)
    (project / "runs/one/provenance/run.json").write_text("{}")
    monkeypatch.setattr(pipeline.project_lock, "checkout_problem", lambda repo: None)
    assert pipeline.unlocked_project("run", ctx, source) is False
    assert "the project has earlier runs" in capsys.readouterr().err
    write_lock(project)
    assert pipeline.unlocked_project("run", ctx, source) is False
    assert capsys.readouterr().err == ""


def test_init_from_a_dirty_checkout_says_no_lock_was_written(tmp_path, monkeypatch):
    monkeypatch.setattr(lock, "checkout_problem", lambda repo: "uncommitted changes")
    line = lock.lock_line_for_new_project(ROOT, tmp_path, tmp_path / "configs/default/config.yaml")
    assert line.startswith("No project lock written (uncommitted changes)") and "lock --config" in line
    assert not (tmp_path / lock.LOCK_NAME).exists()


def test_init_still_finishes_when_the_release_cannot_be_frozen(tmp_path, monkeypatch):
    def refuse(repo, destination):
        raise IdentityError("User data or output cannot be packaged in a release: work", code="REL001")

    monkeypatch.setattr(lock, "checkout_problem", lambda repo: None)
    monkeypatch.setattr("control.release.create_release", refuse)
    line = lock.lock_line_for_new_project(ROOT, tmp_path, tmp_path / "configs/default/config.yaml")
    assert line.startswith("No project lock written ([REL001] User data") and "lock --config" in line


def test_configuration_outside_the_project_root_is_refused(tmp_path):
    config = tmp_path / "elsewhere/config.yaml"
    config.parent.mkdir()
    config.write_text(yaml.safe_dump({"project": {"root": str(tmp_path / "project")}}))
    with pytest.raises(IdentityError) as refused:
        lock.project_of_config(config)
    assert refused.value.code == "LCK009"


def test_effective_configuration_difference_lines():
    old = {"modules": {"report": {"parameters": {"max_rows": 20, "title": "t"}}}}
    new = {"modules": {"report": {"parameters": {"max_rows": 25, "extra": True}}}}
    assert lock.config_difference(old, new) == [
        "  + modules.report.parameters.extra: true (new) [method]",
        "  ~ modules.report.parameters.max_rows: 20 -> 25 [method]",
        '  - modules.report.parameters.title: "t" (removed) [method]',
    ]


def test_upgrade_report_lists_a_moved_file_once():
    old = {"workflow/rules/diversity.smk": "d", "workflow/rules/report.smk": "r"}
    new = {"modules/viral_diversity/rules.smk": "d", "workflow/rules/report.smk": "r2"}
    owners = {
        "modules/viral_diversity/rules.smk": {"viral_diversity"},
        "workflow/rules/report.smk": {"report"},
    }
    assert lock.changed_files(old, new, owners) == [
        "  report:",
        "    ~ workflow/rules/report.smk",
        "  viral_diversity:",
        "    = workflow/rules/diversity.smk -> modules/viral_diversity/rules.smk (moved, same content)",
    ]


def test_declared_operational_parameters_are_not_method_changes():
    old = {"modules": {"viral_catalog": {"parameters": {"query_shards": 16}}}, "run": {"directory": "a"}}
    new = {"modules": {"viral_catalog": {"parameters": {"query_shards": 8}}}, "run": {"directory": "b"}}
    assert lock.config_difference(old, new, ROOT) == [
        "  ~ modules.viral_catalog.parameters.query_shards: 16 -> 8 [operational]",
        '  ~ run.directory: "a" -> "b" [setting]',
    ]
    template_keys = {
        f"{name}.{key}"
        for name in ("viral_catalog", "viral_detection", "euk_rrna")
        for key in yaml.safe_load((ROOT / "modules" / name / "config.yaml").read_text())
    }
    assert lock.operational_parameters(ROOT) <= template_keys  # every declared key exists


def test_lock_from_run_pins_the_release_the_run_recorded(tmp_path):
    project = tmp_path / "project"
    release = create_release(ROOT, project / ".workflow/releases")
    attempt = project / "runs/one/provenance/attempts/a1"
    attempt.mkdir(parents=True)
    (attempt / "record.json").write_text(json.dumps({"started": "2026-11-16", "release": str(release)}))
    path, data, note = lock.lock_from_run(ROOT, project / "runs/one", None, None)
    assert path == project / lock.LOCK_NAME and data["release_id"] == release.name
    assert (data["git_commit"] is None) == bool(note)
    with pytest.raises(IdentityError) as refused:
        lock.lock_from_run(ROOT, project / "runs/one", None, None)
    assert refused.value.code == "LCK006"


def test_lock_from_run_without_a_release_record(tmp_path):
    (tmp_path / "run/provenance").mkdir(parents=True)
    with pytest.raises(IdentityError) as refused:
        lock.lock_from_run(ROOT, tmp_path / "run", None, None)
    assert refused.value.code == "LCK008"


# Acceptance on a temporary clone


def git(repo: Path, *args: str) -> str:
    return subprocess.run([*GIT, "-C", str(repo), *args], check=True, capture_output=True, text=True).stdout


@pytest.fixture
def clone(tmp_path):
    if shutil.which("git") is None or not (ROOT / ".git").exists():
        pytest.skip("needs git and a git checkout")
    listed = subprocess.run(
        ["git", "-C", str(ROOT), "ls-files", "-z", "--cached", "--others", "--exclude-standard"],
        check=True,
        capture_output=True,
    ).stdout.decode()
    repo = tmp_path / "clone"
    for name in filter(None, listed.split("\0")):
        source = ROOT / name
        if source.is_file() and not source.is_symlink():
            (repo / name).parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(source, repo / name)
    git(repo, "init", "-q")
    git(repo, "add", "-A")
    git(repo, "commit", "-qm", "X")
    return repo


def pipeline(repo: Path, *args: str, env: dict | None = None) -> subprocess.CompletedProcess:
    environment = {key: value for key, value in os.environ.items() if key != lock.GUARD}
    return subprocess.run(
        [sys.executable, str(repo / "scripts/pipeline.py"), *args],
        capture_output=True,
        text=True,
        env={**environment, **(env or {})},
    )


def minimal_config(project: Path) -> Path:
    """Report only, no module file: every module setting comes from the release's defaults."""
    project.mkdir(parents=True, exist_ok=True)
    (project / "S1.fna").write_text(">c1\nACGTACGTAC\n")
    (project / "min-samples.tsv").write_text("sample\tcontigs\nS1\tS1.fna\n")
    config = project / "configs/min/config.yaml"
    config.parent.mkdir(parents=True)
    config.write_text(
        yaml.safe_dump(
            {
                "schema_version": 1,
                "project": {"id": "locktest", "root": "../.."},
                "assay": "metagenome",
                "samples": "min-samples.tsv",
                "run": {"directory": "runs/one"},
                "modules": {"report": {"enabled": True}},
            }
        )
    )
    return config


def logging_snakemake(directory: Path, log: Path) -> dict:
    """PATH entries: a snakemake that logs its arguments, and a conda that fails (nothing is installed)."""
    directory.mkdir()
    real = shutil.which("snakemake")
    (directory / "snakemake").write_text(f'#!/bin/sh\nprintf "%s\\n" "$*" >> "{log}"\nexec "{real}" "$@"\n')
    (directory / "conda").write_text("#!/bin/sh\nexit 1\n")
    for name in ("snakemake", "conda"):
        (directory / name).chmod(0o755)
    return {"PATH": f"{directory}{os.pathsep}{os.environ['PATH']}"}


@pytest.mark.skipif(shutil.which("snakemake") is None, reason="needs the controller environment (snakemake)")
def test_locked_project_keeps_its_release_after_an_upstream_commit(clone, tmp_path):
    project = tmp_path / "project"
    commit_x = git(clone, "rev-parse", "HEAD").strip()

    # init writes the lock (D1) from the clean clone.
    created = pipeline(clone, "init", "--project", str(project))
    assert created.returncode == 0, created.stderr
    locked = lock.read_lock(project / lock.LOCK_NAME)
    release_x = locked["release_id"]
    assert locked["git_commit"] == commit_x and "Project lock" in created.stderr
    assert lock.release_id_of(clone) == release_x
    verify_release(project / ".workflow/releases" / release_x)
    config = minimal_config(project)

    # Upstream changes a module default.
    report = clone / "modules/report/config.yaml"
    report.write_text(report.read_text().replace("max_rows: 20", "max_rows: 25"))
    git(clone, "commit", "-qam", "Y")

    planned = pipeline(clone, "plan", "--config", str(config))
    assert planned.returncode == 0, planned.stderr
    assert f"running release {release_x[:12]}" in planned.stderr
    assert "--max-rows 20" in planned.stdout and "--max-rows 25" not in planned.stdout

    # A new run from the clone hands over to release X; Snakemake starts from X's Snakefile and then
    # stops at the (failing) conda probe, so nothing is installed. No release is frozen from the clone.
    log = tmp_path / "snakemake-calls.txt"
    ran = pipeline(clone, "run", "--config", str(config), env=logging_snakemake(tmp_path / "bin", log))
    assert ran.returncode != 0 and f"running release {release_x[:12]}" in ran.stderr
    calls = log.read_text().splitlines()
    assert len(calls) >= 2  # --list-rules inspection, then the run itself
    assert all(f"/.workflow/releases/{release_x}/workflow/Snakefile" in call for call in calls)
    assert [p.name for p in (project / ".workflow/releases").iterdir()] == [release_x]

    # A missing release is rebuilt from the lock's commit with the same id.
    shutil.rmtree(project / ".workflow/releases" / release_x)
    rebuilt = pipeline(clone, "plan", "--config", str(config))
    assert rebuilt.returncode == 0, rebuilt.stderr
    assert f"Rebuilt the locked release {release_x[:12]}" in rebuilt.stderr
    assert verify_release(project / ".workflow/releases" / release_x)["release_id"] == release_x
    assert "--max-rows 20" in rebuilt.stdout

    # upgrade lists the changed default and the changed file under its module.
    shown = pipeline(clone, "upgrade", "--config", str(config))
    assert shown.returncode == 0, shown.stderr
    assert "~ modules.report.parameters.max_rows: 20 -> 25" in shown.stdout
    assert "  report:\n    ~ modules/report/config.yaml" in shown.stdout
    assert lock.read_lock(project / lock.LOCK_NAME)["release_id"] == release_x

    # A dirty checkout writes no lock.
    stray = clone / "workflow/scripts/uncommitted.py"
    stray.write_text("# not committed\n")
    other = tmp_path / "other"
    other_config = minimal_config(other)
    refused = pipeline(clone, "lock", "--config", str(other_config))
    assert (
        refused.returncode == 2 and "ERROR [LCK002]" in refused.stderr and "uncommitted.py" in refused.stderr
    )
    assert not (other / lock.LOCK_NAME).exists()
    assert "ERROR [LCK002]" in pipeline(clone, "upgrade", "--config", str(config), "--accept").stderr
    stray.unlink()

    # Accepting moves the lock and records the move; new plans use the new default.
    accepted = pipeline(clone, "upgrade", "--config", str(config), "--accept")
    assert accepted.returncode == 0, accepted.stderr
    moved = lock.read_lock(project / lock.LOCK_NAME)
    assert moved["release_id"] != release_x and moved["git_commit"] == git(clone, "rev-parse", "HEAD").strip()
    assert [(u["from_release"], u["from_commit"]) for u in moved["upgrades"]] == [(release_x, commit_x)]
    assert "--max-rows 25" in pipeline(clone, "plan", "--config", str(config)).stdout

    # lock --from-run (D2) pins the release a run recorded; --commit is checked by rebuilding.
    (project / lock.LOCK_NAME).unlink()
    attempt = project / "runs/old/provenance/attempts/a1"
    attempt.mkdir(parents=True)
    release_path = project / ".workflow/releases" / release_x
    (attempt / "record.json").write_text(json.dumps({"started": "2026-11-16", "release": str(release_path)}))
    pinned = pipeline(clone, "lock", "--from-run", str(project / "runs/old"))
    assert pinned.returncode == 0 and "records no git commit" in pinned.stderr
    with_commit = pipeline(clone, "lock", "--from-run", str(project / "runs/old"), "--commit", commit_x[:10])
    assert with_commit.returncode == 0, with_commit.stderr
    assert lock.read_lock(project / lock.LOCK_NAME)["git_commit"] == commit_x
    wrong = pipeline(clone, "lock", "--from-run", str(project / "runs/old"), "--commit", "HEAD")
    assert wrong.returncode == 2 and "ERROR [LCK006]" in wrong.stderr
