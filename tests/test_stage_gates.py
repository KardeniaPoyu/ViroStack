"""No gate files in the DAG (decision D4 of the staged hand-over goal in docs/development/roadmap/).

A workflow that makes one gate file such as `RUN/stages/stage1_gate.pass` from the hashes of its code
and configuration files, an input of every rule of a stage, reruns the whole stage after any edit.
ViroStack keeps stage acceptance records in `RUN/stages/` outside the DAG. These tests read the real job graphs of the
fixture scenarios (the plan-fingerprint baselines, which `scripts/plan_fingerprint.py check` keeps equal
to the current code, and live dry runs) and fail when

* a rule reads or writes a control record (`RUN/stages/`, `RUN/provenance/`, `RUN/.writer/`), or
* one file inside the run that is made from no data (only code, configuration, or nothing; or placed
  there by hand) is read by rules of two or more modules: the gate pattern.

Files outside the run (databases, sample reads, declared inputs) are shared on purpose and never
counted; neither are run products made from data, such as the vOTU catalog that many modules read.
"""

import json
import os
import shutil
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT / "workflow/scripts"))
import plan_fingerprint  # noqa: E402
from control.config import MODULES  # noqa: E402
from control.stage_acceptance import record_path  # noqa: E402
from control.stages import load_stages  # noqa: E402

SNAKEMAKE = shutil.which("snakemake")
needs_snakemake = pytest.mark.skipif(SNAKEMAKE is None, reason="Snakemake controller unavailable")

RUN = "<PROJECT>/runs/a/"  # the fixture run directory after normalisation (plan_fingerprint)
REPO = "<REPO>/"
CONFIGURATION = {f"<PROJECT>/{name}" for name in ("config.yaml", "samples.tsv", "databases.yaml")}
CONTROL = ("stages/", "provenance/", ".writer/")
GATE_OWNERS = 2
# Shared files made from configuration only that are data for every reader, with the reason.
ALLOWED = {
    "work/mag/effective.json": "the MAG track's effective settings (rule params only); every MAG rule "
    "reads them, and they change only when MAG settings change, which changes MAG results anyway",
}


def relative(path):
    return path[len(RUN) :] if path.startswith(RUN) else None


def owner(job):
    """Module (or shared rule group) of a job: results|work|logs/OWNER/... of its outputs and logs."""
    for path in job.get("output", []) + job.get("log", []) + job.get("benchmark", []):
        parts = (relative(path) or "").split("/")
        if parts[0]:
            return parts[1] if parts[0] in ("results", "work", "logs") and len(parts) > 1 else parts[0]
    return None


def is_target_rule(job):
    return job["rule"] == "all" or job["rule"].startswith("stage_")


def control_record_problems(jobs):
    return [
        f"rule {job['rule']}: {kind} {relative(path)} is a control record; the workflow must not touch it"
        for job in jobs
        for kind in ("input", "output", "log")
        for path in job.get(kind, [])
        if (relative(path) or "").startswith(CONTROL)
    ]


def shared_data_free_files(jobs):
    """Run file -> owners of the jobs reading it, for files read by GATE_OWNERS or more owners and made
    from no data: every input upstream of them is a repository file or configuration, or nothing."""
    producer = {path: job for job in jobs for path in job.get("output", [])}

    def made_by(path):
        if path in producer:
            return producer[path]
        return next((job for out, job in producer.items() if path.startswith(out.rstrip("/") + "/")), None)

    memo = {}

    def data_free(path):
        if path not in memo:
            if relative(path) is None:
                memo[path] = path.startswith(REPO) or path in CONFIGURATION
            else:
                job = made_by(path)  # None: placed in the run by hand or by the control plane
                memo[path] = job is None or all(data_free(item) for item in job.get("input", []))
        return memo[path]

    readers = defaultdict(set)
    for job in jobs:
        who = owner(job)
        if who is None or is_target_rule(job):
            continue
        for path in job.get("input", []):
            if relative(path) is not None:
                readers[path].add(who)
    return {
        relative(path): sorted(owners)
        for path, owners in sorted(readers.items())
        if len(owners) >= GATE_OWNERS and data_free(path)
    }


def gate_problems(jobs):
    problems = control_record_problems(jobs)
    for path, owners in shared_data_free_files(jobs).items():
        if path not in ALLOWED:
            problems.append(
                f"{path} is a run-wide marker: made from no data, read by rules of {len(owners)} modules "
                f"({', '.join(owners)}); a change to it reruns all of them"
            )
    return problems


def baselines():
    for path in sorted(plan_fingerprint.BASELINES.glob("*__*.json")):
        record = json.loads(path.read_text())
        if record["status"] == "ok":
            yield path.stem, record["jobs"]


def test_no_scenario_has_a_gate_or_touches_a_control_record():
    checked = 0
    for name, jobs in baselines():
        assert gate_problems(jobs) == [], name
        checked += 1
    assert checked >= 40


def test_the_allowed_shared_files_still_exist():
    seen = {path for _, jobs in baselines() for path in shared_data_free_files(jobs)}
    assert set(ALLOWED) <= seen, "remove allowlist entries the DAG no longer has"


def job(rule, inputs=(), outputs=()):
    return {"rule": rule, "input": list(inputs), "output": list(outputs)}


def test_the_rule_separates_data_from_markers():
    reads = "<PROJECT>/S1_r1.fq"
    catalog = RUN + "results/viral_catalog/representatives.fna"
    marker = RUN + "work/gate/stage1.pass"
    jobs = [
        job("catalog", [reads], [catalog]),
        *(job(f"use_{m}", [catalog], [RUN + f"results/{m}/out.tsv"]) for m in ("a", "b", "c")),
        job("gate", [REPO + "workflow/Snakefile", "<PROJECT>/config.yaml"], [marker]),
        job("qc", [reads, marker], [RUN + "results/qc/S1/status.json"]),
        job("assembly", [reads, marker], [RUN + "results/assembly/S1/status.json"]),
        job("all", [catalog, marker]),
    ]
    assert gate_problems(jobs) == [
        "work/gate/stage1.pass is a run-wide marker: made from no data, read by rules of 2 modules "
        "(assembly, qc); a change to it reruns all of them"
    ]
    # Read by one module only, or made from data, it is not a gate.
    assert gate_problems([j for j in jobs if j["rule"] != "assembly"]) == []
    jobs[4]["input"].append(reads)
    assert gate_problems(jobs) == []
    # A file nobody makes (placed by hand) and read by two modules is one.
    placed = RUN + "flags/ok"
    assert len(
        gate_problems([job("x", [placed], [RUN + "results/x/o"]), job("y", [placed], [RUN + "logs/y/l"])])
    )
    assert control_record_problems([job("r", [RUN + "stages/reads.accepted.json"], [RUN + "results/r/o"])])


def fixture_plan(project, modules, snakefile=ROOT / "workflow/Snakefile", repo=ROOT, prepare=None):
    """Normalised jobs of a dry run of a fixture project (the plan-fingerprint fixture)."""
    config = plan_fingerprint.make_project(project, modules)
    if prepare:
        prepare(project / "runs/a")
    done = subprocess.run(
        [
            SNAKEMAKE,
            "-s",
            str(snakefile),
            "--configfile",
            str(config),
            "--directory",
            str(project / "runs/a"),
            "--runtime-source-cache-path",
            str(project / "cache"),
            "--cores",
            "1",
            "--rerun-triggers",
            "mtime",
            "--dry-run",
            "--printshellcmds",
        ],
        capture_output=True,
        text=True,
        timeout=plan_fingerprint.TIMEOUT,
        env=dict(os.environ, VIROME_INSPECT_FILE=str(project / "inspection.json")),
    )
    assert done.returncode == 0, done.stdout[-2000:] + done.stderr[-2000:]
    normalise = plan_fingerprint.normaliser(project)
    forms = plan_fingerprint.path_forms(Path(repo))

    def both(text):
        for form in forms:
            text = text.replace(form, "<REPO>")
        return normalise(text)

    return plan_fingerprint.parse_jobs(done.stdout, both)


def write_stage_records(run):
    for name, _ in load_stages(ROOT, MODULES):
        path = record_path(run, name)
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(json.dumps({"schema": "virostack.stage-acceptance/1", "stage": name}))


@needs_snakemake
def test_stage_records_change_no_plan(tmp_path):
    """Writing an acceptance record for every stage leaves the plan of every module identical."""
    modules = plan_fingerprint.scenarios()["combo/all_modules"]
    without = fixture_plan(tmp_path / "without", modules)
    with_records = fixture_plan(tmp_path / "with", modules, prepare=write_stage_records)
    assert with_records == without and len(without) > 100
    assert gate_problems(with_records) == []


GATE = """

# ---- injected by tests/test_stage_gates.py ----
GATE_FILE = str(CTX.run / "work/gate/stage1_gate.pass")


rule injected_gate:
    input:
        str(REPO / "workflow/Snakefile"),
    output:
        GATE_FILE,
    shell:
        "touch {output}"


for _rule in list(workflow.rules):
    if _rule.name != "injected_gate" and _rule.name != "all" and not _rule.name.startswith("stage_"):
        _rule.set_input(injected_gate=GATE_FILE)
"""

RECORD_INPUT = """

# ---- injected by tests/test_stage_gates.py ----
for _rule in list(workflow.rules):
    if _rule.name.startswith("viral_"):
        _rule.set_input(accepted=str(CTX.run / "stages/reads.accepted.json"))
"""


@needs_snakemake
@pytest.mark.parametrize(
    "code,expected",
    [
        (GATE, "work/gate/stage1_gate.pass is a run-wide marker: made from no data, read by rules of"),
        (RECORD_INPUT, "input stages/reads.accepted.json is a control record"),
    ],
    ids=["run-wide gate file", "acceptance record as input"],
)
def test_an_injected_gate_is_caught(tmp_path, code, expected):
    copy = tmp_path / "checkout"
    for name in ("workflow", "modules", "config", "resources", "schemas"):
        shutil.copytree(ROOT / name, copy / name, ignore=shutil.ignore_patterns("__pycache__"))
    snakefile = copy / "workflow/Snakefile"
    snakefile.write_text(snakefile.read_text() + code)
    modules = plan_fingerprint.scenarios()["combo/core_viral"]
    jobs = fixture_plan(tmp_path / "project", modules, snakefile, copy, prepare=write_stage_records)
    problems = gate_problems(jobs)
    assert any(expected in problem for problem in problems), problems
