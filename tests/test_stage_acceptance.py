"""Stage acceptance (`scripts/acceptance.py --run RUN --stage NAME`): checks a stage, then writes the one
record RUN/stages/NAME.accepted.json, which no rule reads; refuses with STG codes otherwise."""

import getpass
import hashlib
import importlib.util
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
sys.path.insert(0, str(ROOT / "tests"))
from control.config import MODULES, load_context  # noqa: E402
from control.identity import begin_attempt, file_hash, finish_attempt  # noqa: E402
from control.products import record_products  # noqa: E402
from control.release import create_release  # noqa: E402
from control.snapshot import freeze_configuration  # noqa: E402
from control.stage_acceptance import (  # noqa: E402
    TARGETS_FILE,
    accept_stage,
    accepted_stages,
    record_path,
    record_targets,
)
from control.stages import load_stages  # noqa: E402
from control.status import build_report, host_name, render_text  # noqa: E402
from control.status_schema import validate  # noqa: E402
from test_status import IDENTITY, release  # noqa: E402,F401

spec = importlib.util.spec_from_file_location("acceptance_stage", ROOT / "scripts/acceptance.py")
acceptance = importlib.util.module_from_spec(spec)
spec.loader.exec_module(acceptance)

STAGES = load_stages(ROOT, MODULES)
ENABLED = ["qc", "assembly", "viral_detection", "viral_catalog", "result_summary", "report"]
CONFIG = {"modules": {name: {"enabled": True, "parameters": {}} for name in ENABLED}}
# Declared targets per module, relative to RUN; reads and viruses are produced, report is not.
TARGETS = {
    "qc": ["results/qc/S1/status.json", "results/qc/S2/status.json"],
    "assembly": ["results/assembly/S1/status.json", "results/assembly/S1/contigs.fna"],
    "viral_detection": ["results/viral_detection/S1/status.json"],
    "viral_catalog": [
        "results/viral_catalog/status.json",
        "results/viral_catalog/representatives.fna",
        "results/viral_catalog/tables",
    ],
    "result_summary": ["results/result_summary/status.json"],
    "report": ["report/index.html"],
}
PRODUCED = ("qc", "assembly", "viral_detection", "viral_catalog")


def write(path, text):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)


def produce(run, module):
    """The module's declared targets, written as its rules would, and recorded as completed products."""
    outputs = []
    for relative in TARGETS[module]:
        path = run / relative
        if relative.endswith("status.json"):
            write(path, json.dumps({"output_schema_version": 1, "state": "completed"}))
        elif relative.endswith("tables"):
            write(path / "clusters.tsv", "rep\tmembers\nv1\tv1\n")
            write(path / "members.tsv", "member\trep\nv1\tv1\n")
        else:
            write(path, ">v1\nACGTACGT\n")
        outputs.append(path)
    record_products(SimpleNamespace(run=run), outputs)


def staged_run(tmp_path, release, state="succeeded", until=("stage_viruses",), targets=True):  # noqa: F811
    """A run whose latest attempt stopped after `viruses`: reads and viruses delivered, report not."""
    run = tmp_path / "proj/runs/one"
    attempt = begin_attempt(run, IDENTITY, CONFIG, release, until=list(until))
    if targets:
        declared = [str(run / path) for module in ENABLED for path in TARGETS[module]]
        record_targets(run, attempt, STAGES, declared, ENABLED)
    for module in PRODUCED:
        produce(run, module)
    finish_attempt(run, attempt, state)
    return run


def tree(run):
    return {
        str(p.relative_to(run)): hashlib.sha256(p.read_bytes()).hexdigest() if p.is_file() else "dir"
        for p in sorted(run.rglob("*"))
    }


def cli(*argv):
    return acceptance.main(["--run", *map(str, argv)])


def test_the_attempt_record_lists_each_stage_with_its_enabled_modules_and_their_targets(tmp_path, release):  # noqa: F811
    run = staged_run(tmp_path, release)
    attempt = build_report(run)["attempts"]["latest"]["attempt"]
    record = json.loads((run / "provenance/attempts" / attempt / TARGETS_FILE).read_text())
    stages = {item["name"]: item["modules"] for item in record["stages"]}
    assert list(stages) == [name for name, _ in STAGES]
    assert stages["reads"] == ["qc", "assembly"] and stages["mags"] == []
    assert record["targets"]["viral_catalog"] == sorted(TARGETS["viral_catalog"])


def test_accepting_a_complete_stage_writes_one_record_and_nothing_else(tmp_path, release, capsys):  # noqa: F811
    run = staged_run(tmp_path, release)
    before = tree(run)
    assert cli(run, "--stage", "viruses", "--note", "checked assembly sizes") == 0
    out = capsys.readouterr().out
    target = record_path(run, "viruses")
    assert f"Accepted: {target}" in out and "not scientific acceptance" in out
    after = tree(run)
    assert set(after) - set(before) == {"stages", "stages/viruses.accepted.json"}
    assert {key: after[key] for key in before} == before
    record = json.loads(target.read_text())
    attempt = record["attempt"]["attempt"]
    assert record["schema"] == "virostack.stage-acceptance/1"
    assert (record["stage"], record["stages"]) == ("viruses", ["reads", "viruses"])
    assert record["accepted_by"] == getpass.getuser() and record["note"] == "checked assembly sizes"
    assert record["release"] == {"path": str(release), "id": release.name}
    assert record["config_sha256"] == file_hash(
        run / "provenance/attempts" / attempt / "effective-config.json"
    )
    assert record["run_identity"] == json.loads((run / "provenance/run.json").read_text())["identity"]
    assert sorted(record["modules"]) == sorted(PRODUCED)
    assert {item["status"] for item in record["modules"].values()} == {"completed"}
    checked = {item["path"]: item for item in record["files"]}
    assert "results/viral_catalog/tables/members.tsv" in checked and "report/index.html" not in checked
    assert checked["results/assembly/S1/contigs.fna"]["bytes"] == len(">v1\nACGTACGT\n")
    assert {item["receipt"] for item in checked.values()} == {"matches"}

    report = build_report(run)
    assert validate(report) == []
    assert report["accepted_stages"] == [
        {
            "stage": "viruses",
            "accepted_at": record["accepted_at"],
            "accepted_by": getpass.getuser(),
            "record": str(target),
        }
    ]
    assert "Accepted stages:\n  viruses: " in render_text(report)


def test_dry_run_checks_and_writes_nothing(tmp_path, release, capsys):  # noqa: F811
    run = staged_run(tmp_path, release)
    before = tree(run)
    out_file = tmp_path / "record.json"
    assert cli(run, "--stage", "reads", "--dry-run", "--json", out_file) == 0
    assert tree(run) == before
    assert "Dry run: nothing written" in capsys.readouterr().out
    assert json.loads(out_file.read_text())["stages"] == ["reads"]


def test_a_record_is_never_overwritten(tmp_path, release, capsys):  # noqa: F811
    run = staged_run(tmp_path, release)
    assert cli(run, "--stage", "reads") == 0
    first = record_path(run, "reads").read_bytes()
    capsys.readouterr()
    assert cli(run, "--stage", "reads") == 2
    err = capsys.readouterr().err
    assert "ERROR [STG003]" in err and "DOCS: docs/usage/errors.md#stg003" in err
    assert record_path(run, "reads").read_bytes() == first
    assert [p.name for p in (run / "stages").iterdir()] == ["reads.accepted.json"]


def test_a_stage_whose_modules_have_not_run_is_refused_with_its_problems(tmp_path, release, capsys):  # noqa: F811
    run = staged_run(tmp_path, release)
    before = tree(run)
    assert cli(run, "--stage", "report") == 1
    err = capsys.readouterr().err
    assert "PROBLEM: result_summary: results/result_summary/status.json is missing" in err
    assert "PROBLEM: report: report/index.html is missing" in err
    assert "ERROR [STG002]" in err and "NEXT: " in err
    assert tree(run) == before


def break_status(run):
    write(run / "results/viral_detection/S1/status.json", json.dumps({"state": "failed"}))


def delete_target(run):
    (run / "results/viral_catalog/representatives.fna").unlink()


def grow_target(run):
    with (run / "results/assembly/S1/contigs.fna").open("a") as handle:
        handle.write(">v2\nAC\n")


def alter_target_without_changing_its_size(run):
    path = run / "results/assembly/S1/contigs.fna"
    raw = path.read_bytes()
    path.write_bytes(b"!" + raw[1:])


def link_target_outside_run(run):
    path = run / "results/assembly/S1/contigs.fna"
    external = run.parent / "external.fna"
    external.write_bytes(path.read_bytes())
    path.unlink()
    path.symlink_to(external)


def forget_product(run):
    receipt = run / "provenance/products.json"
    data = json.loads(receipt.read_text())
    del data["files"]["results/qc/S2/status.json"]
    receipt.write_text(json.dumps(data))


def add_member(run):
    write(run / "results/viral_catalog/tables/extra.tsv", "x\n")


def add_directory_link(run):
    other = run.parent / "outside"
    other.mkdir()
    (run / "results/viral_catalog/tables/extra").symlink_to(other, target_is_directory=True)


def alter_receipted_nested_status(run):
    path = run / "results/viral_detection/S1/secondary.status.json"
    write(path, '{"state":"no_hits", "flag": 0}\n')
    record_products(SimpleNamespace(run=run), [path])
    write(path, '{"state":"no_hits", "flag": 1}\n')


@pytest.mark.parametrize(
    "damage,problem",
    [
        (break_status, "viral_detection: results/viral_detection/S1/status.json: state is failed"),
        (delete_target, "viral_catalog: results/viral_catalog/representatives.fna is missing"),
        (
            grow_target,
            "assembly: results/assembly/S1/contigs.fna has 20 bytes, the products receipt recorded 13",
        ),
        (alter_target_without_changing_its_size, "assembly: results/assembly/S1/contigs.fna SHA-256 differs"),
        (
            link_target_outside_run,
            "assembly: results/assembly/S1/contigs.fna is a linked or out-of-run stage target",
        ),
        (forget_product, "qc: results/qc/S2/status.json is not recorded as a completed product"),
        (
            add_member,
            "viral_catalog: results/viral_catalog/tables/ holds other files than the products receipt",
        ),
        (
            add_directory_link,
            "viral_catalog: results/viral_catalog/tables/ holds other files than the products receipt",
        ),
        (
            alter_receipted_nested_status,
            "viral_detection: results/viral_detection/S1/secondary.status.json SHA-256 differs",
        ),
    ],
)
def test_an_unfinished_or_changed_module_blocks_acceptance(tmp_path, release, damage, problem):  # noqa: F811
    run = staged_run(tmp_path, release)
    damage(run)
    with pytest.raises(Exception) as refused:
        accept_stage(run, "viruses")
    assert refused.value.code == "STG002"
    assert any(item.startswith(problem) for item in refused.value.problems), refused.value.problems
    assert not (run / "stages").exists()


def test_a_module_without_status_json_is_reported_not_assumed(tmp_path, release):  # noqa: F811
    run = staged_run(tmp_path, release)
    receipt = run / "provenance/products.json"
    data = json.loads(receipt.read_text())
    del data["files"]["results/viral_catalog/status.json"]
    receipt.write_text(json.dumps(data))
    (run / "results/viral_catalog/status.json").unlink()
    TARGETS_WITHOUT = {**TARGETS, "viral_catalog": TARGETS["viral_catalog"][1:]}
    attempt = build_report(run)["attempts"]["latest"]["attempt"]
    declared = [str(run / path) for module in ENABLED for path in TARGETS_WITHOUT[module]]
    record_targets(run, attempt, STAGES, declared, ENABLED)
    _, record = accept_stage(run, "viruses", write=False)
    assert record["modules"]["viral_catalog"]["status"] == "no status.json"
    assert record["modules"]["viral_catalog"]["status_files"] == []
    assert "viral_catalog: no status.json, only its delivered files were checked" in record["warnings"]


def test_a_failed_attempt_still_accepts_the_stages_it_finished(tmp_path, release):  # noqa: F811
    run = staged_run(tmp_path, release, state="failed", until=())
    path, record = accept_stage(run, "viruses")
    assert path.is_file() and record["attempt"]["state"] == "failed"


def test_a_running_run_is_refused(tmp_path, release, capsys):  # noqa: F811
    run = tmp_path / "proj/runs/one"
    begin_attempt(run, IDENTITY, CONFIG, release)  # the guard stays held by this (live) process
    assert cli(run, "--stage", "reads") == 2
    assert "ERROR [STG001]" in capsys.readouterr().err
    assert not (run / "stages").exists()


def test_a_controller_starting_on_a_finished_run_is_refused(tmp_path, release):  # noqa: F811
    run = staged_run(tmp_path, release)
    # A new controller holds the guard before it records its attempt; the latest record is finished.
    write(
        run / ".writer/owner.json",
        json.dumps({"attempt": "next", "pid": os.getpid(), "hostname": host_name(), "started": "now"}),
    )
    with pytest.raises(Exception) as refused:
        accept_stage(run, "viruses")
    assert refused.value.code == "STG001" and "writer guard" in str(refused.value)
    assert not (run / "stages").exists()


def test_an_interrupted_attempt_is_refused(tmp_path, release):  # noqa: F811
    run = tmp_path / "proj/runs/one"
    begin_attempt(run, IDENTITY, CONFIG, release)
    (run / ".writer/owner.json").unlink()  # the record still says running, the guard is gone
    (run / ".writer").rmdir()
    with pytest.raises(Exception) as refused:
        accept_stage(run, "reads")
    assert refused.value.code == "STG001" and "interrupted" in str(refused.value)


def test_a_run_from_an_older_release_without_stage_targets_is_refused(tmp_path, release, capsys):  # noqa: F811
    run = staged_run(tmp_path, release, targets=False)
    assert cli(run, "--stage", "reads") == 2
    assert "ERROR [STG004]" in capsys.readouterr().err
    assert not (run / "stages").exists()


def test_not_a_run_and_an_unknown_stage(tmp_path, release, capsys):  # noqa: F811
    assert cli(tmp_path, "--stage", "reads") == 2
    assert "ERROR [IDN001]" in capsys.readouterr().err
    run = staged_run(tmp_path, release)
    with pytest.raises(SystemExit):
        cli(run, "--stage", "nope")
    with pytest.raises(SystemExit):
        cli(run, "--note", "x")


def test_status_lists_an_unreadable_record_by_its_file_name(tmp_path, release):  # noqa: F811
    run = staged_run(tmp_path, release)
    write(run / "stages/reads.accepted.json", "{not json")
    assert accepted_stages(run) == [
        {
            "stage": "reads",
            "accepted_at": None,
            "accepted_by": None,
            "record": str(run / "stages/reads.accepted.json"),
        }
    ]
    assert validate(build_report(run)) == []


def test_a_stage_with_no_enabled_module_has_nothing_to_accept(tmp_path, release):  # noqa: F811
    run = staged_run(tmp_path, release)
    attempt = build_report(run)["attempts"]["latest"]["attempt"]
    declared = [str(run / path) for path in TARGETS["report"]]
    record_targets(run, attempt, STAGES, declared, ["report"])
    with pytest.raises(Exception) as refused:
        accept_stage(run, "annotate")
    assert refused.value.code == "STG002" and "nothing to check" in str(refused.value)
    assert not (run / "stages").exists()


@pytest.mark.skipif(shutil.which("snakemake") is None, reason="Snakemake controller unavailable")
def test_a_real_staged_run_records_its_targets_and_a_record_reruns_nothing(tmp_path, capsys):
    """Report-only project run by Snakemake from a frozen release, as `run --stage` does (without
    Conda, which a report-only run does not need): the attempt records its stage targets, the stop
    cannot be accepted for the report yet, the rest runs, the report is accepted, and a further
    start finds nothing to do although RUN/stages holds records."""
    frozen_release = create_release(ROOT, tmp_path / "releases")
    project = tmp_path / "project"
    (project / "configs").mkdir(parents=True)
    (project / "S1.fna").write_text(">c1\nACGTACGTAC\n")
    (project / "samples.tsv").write_text("sample\tcontigs\nS1\tS1.fna\n")
    config = project / "configs/config.yaml"
    config.write_text(
        yaml.safe_dump(
            {
                "schema_version": 1,
                "project": {"id": "staged", "root": ".."},
                "assay": "metagenome",
                "samples": "samples.tsv",
                "run": {"directory": "runs/one"},
                "modules": {"report": {"enabled": True}},
            }
        )
    )
    ctx = load_context(config, frozen_release)
    frozen = freeze_configuration(ctx)
    run = ctx.run
    run.mkdir(parents=True)

    def snakemake(*extra):
        done = subprocess.run(
            [
                shutil.which("snakemake"),
                "--snakefile",
                str(frozen_release / "workflow/Snakefile"),
                "--configfile",
                str(frozen),
                "--directory",
                str(run),
                "--runtime-source-cache-path",
                str(run / ".snakemake/source-cache"),
                "--cores",
                "1",
                *extra,
            ],
            capture_output=True,
            text=True,
            timeout=300,
        )
        assert done.returncode == 0, done.stdout[-2000:] + done.stderr[-2000:]
        return done.stdout + done.stderr

    snakemake("--until", "stage_mags")
    (targets,) = (run / "provenance/attempts").glob(f"*/{TARGETS_FILE}")
    assert json.loads(targets.read_text())["targets"] == {"report": ["report/index.html"]}
    assert cli(run, "--stage", "report") == 1
    assert "PROBLEM: report: report/index.html is missing" in capsys.readouterr().err
    assert cli(run, "--stage", "mags") == 1  # nothing is enabled up to mags
    assert "localrule report:" in snakemake()
    assert cli(run, "--stage", "report") == 0
    record = json.loads(record_path(run, "report").read_text())
    assert record["modules"] == {
        "report": {"stage": "report", "status": "no status.json", "status_files": [], "declared_outputs": 1}
    }
    assert record["release"]["id"] == frozen_release.name
    write(run / "stages/extra.accepted.json", "{}")
    assert "Nothing to be done" in snakemake()


def test_an_empty_delivered_file_of_a_module_without_status_json_is_warned_about(tmp_path, release):  # noqa: F811
    run = staged_run(tmp_path, release)
    empty = run / "results/viral_catalog/representatives.fna"
    empty.write_text("")
    record_products(SimpleNamespace(run=run), [empty])  # the products receipt now records the empty file
    receipt = run / "provenance/products.json"
    data = json.loads(receipt.read_text())
    del data["files"]["results/viral_catalog/status.json"]
    receipt.write_text(json.dumps(data))
    (run / "results/viral_catalog/status.json").unlink()
    attempt = build_report(run)["attempts"]["latest"]["attempt"]
    without = {**TARGETS, "viral_catalog": TARGETS["viral_catalog"][1:]}
    record_targets(run, attempt, STAGES, [str(run / p) for m in ENABLED for p in without[m]], ENABLED)
    _, record = accept_stage(run, "viruses", write=False)
    assert (
        "viral_catalog: results/viral_catalog/representatives.fna is empty and the module records no state"
        in record["warnings"]
    )
