"""The plan fingerprint tool: normalisation is stable, and the checked-in baseline covers every scenario.

These tests do not compare the baseline with the current code (that would fail on every intended
change); run ``python scripts/plan_fingerprint.py check`` for that when refactoring.
"""

import importlib.util
import json
import shutil
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("plan_fingerprint", ROOT / "scripts/plan_fingerprint.py")
pf = importlib.util.module_from_spec(spec)
sys.modules["plan_fingerprint"] = pf
spec.loader.exec_module(pf)

DRY_RUN = """\
Building DAG of jobs...
Job stats:
job         count
--------  -------
qc_reads        1
all             1
total           2


[Mon Nov 16 00:07:40 2026]
rule qc_reads:
    input: {project}/b.fq, {project}/a.fq
    output: {project}/runs/a/out.json
    log: {project}/runs/a/log.txt
    jobid: {jobid}
    reason: Missing output files: {project}/runs/a/out.json; Input files updated by another job: {reasons}
    wildcards: sample=S1
    resources: tmpdir=/var/folders/zz/T, runtime=120, mem_mb=4000
Shell command: {python} {script} --out {project}/runs/a/out.json


[Mon Nov 16 00:07:41 2026]
rule all:
    input: {project}/runs/a/out.json
    jobid: 0
    reason: Input files updated by another job: {project}/runs/a/out.json
    resources: tmpdir=/var/folders/zz/T
Shell command: None
Job stats:
job         count
--------  -------
all             1
total           1
"""


def render(project: Path, *, jobid: int, reasons: str, python: str, script: str) -> str:
    return DRY_RUN.format(project=project, jobid=jobid, reasons=reasons, python=python, script=script)


def parse(project: Path, text: str) -> list[dict]:
    return pf.parse_jobs(text, pf.normaliser(project)) if text else []


def test_machine_specific_text_does_not_change_the_fingerprint(tmp_path):
    first = tmp_path / "one"
    second = tmp_path / "two with space"
    for path in (first, second):
        path.mkdir()
    a = render(
        first,
        jobid=7,
        reasons=f"{first}/x, {first}/y",
        python="/opt/envA/bin/python3.11",
        script=f"'{ROOT}/workflow/scripts/reads/process.py'",
    )
    b = render(
        second,
        jobid=3,
        reasons=f"{second}/y, {second}/x",
        python="/srv/other/bin/python",
        script=f"{ROOT}/workflow/scripts/reads/process.py",
    )
    jobs_a, jobs_b = parse(first, a), parse(second, b)
    assert jobs_a == jobs_b
    assert [job["rule"] for job in jobs_a] == ["all", "qc_reads"]
    qc = jobs_a[1]
    assert (
        qc["command"] == "<PYTHON> <REPO>/workflow/scripts/reads/process.py --out <PROJECT>/runs/a/out.json"
    )
    assert qc["input"] == ["<PROJECT>/a.fq", "<PROJECT>/b.fq"]
    assert qc["resources"] == {"runtime": "120", "mem_mb": "4000"}
    assert "command" not in jobs_a[0]


def test_a_checkout_path_escaped_inside_json_settings_is_normalised(tmp_path, monkeypatch):
    """A rule passes settings as JSON; json.dumps writes a non-ASCII checkout path as \\uXXXX escapes."""
    repo = tmp_path / "迁移目标位置" / "checkout"
    monkeypatch.setattr(pf, "REPO", repo)
    settings = json.dumps({"anicalc_script": f"{repo}/workflow/scripts/vendor/checkv/anicalc.py"})
    assert "\\u" in settings
    text = pf.normaliser(tmp_path / "project")(f"build --settings '{settings}'")
    assert (
        text
        == """build --settings '{"anicalc_script": "<REPO>/workflow/scripts/vendor/checkv/anicalc.py"}'"""
    )


def test_a_changed_resource_or_command_changes_the_jobs(tmp_path):
    base = render(tmp_path, jobid=1, reasons="x", python="python", script="s.py")
    assert parse(tmp_path, base) != parse(tmp_path, base.replace("mem_mb=4000", "mem_mb=4001"))
    assert parse(tmp_path, base) != parse(tmp_path, base.replace("--out", "--output"))


def test_code_closure_hashes_scripts_and_their_helpers():
    jobs = [{"rule": "qc_reads", "command": "python <REPO>/workflow/scripts/reads/process.py --x 1"}]
    closure = pf.code_closure(jobs)
    assert "workflow/scripts/reads/process.py" in closure
    assert all(len(value) == 64 for value in closure.values())
    assert set(closure) > {"workflow/scripts/reads/process.py"}  # helpers it imports are included


def test_job_environment_follows_the_wildcard_that_selects_it():
    caller = {"rule": "viral_caller", "wildcards": {"sample": "S1", "tool": "deepvirfinder"}}
    assert pf.job_environments(caller) == ["dvf"]
    assert pf.job_environments({"rule": "qc_reads", "wildcards": {"sample": "S1"}}) == ["fastp"]
    assert pf.job_environments({"rule": "all", "wildcards": {}}) == []


def test_scenarios_cover_the_verified_caller_and_every_recipe():
    names = pf.scenarios()
    assert names["verified/viral_detection_dvf"]["viral_detection"]["parameters"]["tools"] == {
        "deepvirfinder": True
    }
    for path in pf.RECIPES.glob("*.yaml"):
        assert f"recipe/{path.stem}" in names
    assert names["paper/mock15"]["viral_detection"]["parameters"]["tools"]["deepvirfinder"] is True


def test_baseline_jobs_have_readable_requested_environments():
    for name in pf.scenarios():
        record = json.loads(pf.file_for(name, pf.BASELINES).read_text())
        used = {env for job in record["jobs"] for env in job.get("environments", [])}
        assert not [env for env in used if env.startswith("<")], f"{name}: unresolved environment"
        assert used <= set(record["requested_environments"]), f"{name}: job environment not requested"


def test_scenarios_cover_every_module_alone():
    names = pf.scenarios()
    for module in pf.MODULES:
        assert f"alone/{module}" in names, f"add a scenario for {module}"


def test_checked_in_baseline_lists_every_scenario():
    meta = json.loads((pf.BASELINES / "_meta.json").read_text())
    assert (
        meta["format"] == pf.FORMAT
    ), "fingerprint format changed; run: python scripts/plan_fingerprint.py update"
    assert meta["scenarios"] == sorted(
        pf.scenarios()
    ), "scenarios changed; run: python scripts/plan_fingerprint.py update"
    for name in pf.scenarios():
        path = pf.file_for(name, pf.BASELINES)
        assert path.is_file(), f"missing baseline file for {name}"
        assert json.loads(path.read_text())["status"] == "ok", f"{name} has no plan in the baseline"


@pytest.mark.skipif(shutil.which("snakemake") is None, reason="Snakemake controller unavailable")
def test_a_scenario_is_deterministic_and_matches_its_own_record():
    first = pf.fingerprint("alone/qc", pf.scenarios()["alone/qc"])
    second = pf.fingerprint("alone/qc", pf.scenarios()["alone/qc"])
    assert first == second
    assert first["status"] == "ok" and pf.describe_difference(first, second) == []
