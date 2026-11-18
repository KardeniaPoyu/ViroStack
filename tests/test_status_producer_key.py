"""`status` and stage acceptance read producers that write `status` instead of `state` (goal audit-batch3 I1).

lib/states.py producers write ``{"state": ...}``; the extensions (crispr) and the MAG steps (mag_quality)
write ``{"status": ...}`` in their own words. ``status --json`` and ``acceptance.py --stage`` read only
``state``, so those modules were ``unreadable`` and a stage holding them could never be accepted. One
helper (``control.status.recorded_state``) now reads ``state``, else ``status`` through the producers'
words; ``state`` wins when both are present. The HTML report already reads both (audit V27).

The status records are the ones the producers' own functions write (``extensions/operations.state``,
``mag/operations.write_status``); no tool is run.
"""

import importlib.util
import json
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow/scripts"))
sys.path.insert(0, str(ROOT / "tests"))
sys.path.insert(0, str(ROOT / "workflow/scripts/mag"))
from control.config import MODULES  # noqa: E402
from control.identity import begin_attempt, finish_attempt  # noqa: E402
from control.products import record_products  # noqa: E402
from control.stage_acceptance import accept_stage, record_targets  # noqa: E402
from control.stages import load_stages  # noqa: E402
from control import status  # noqa: E402
from control.status import build_report  # noqa: E402
from control.status_schema import validate  # noqa: E402
from test_status import IDENTITY, release  # noqa: E402,F401


def load(name, relative):
    spec = importlib.util.spec_from_file_location(name, ROOT / relative)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


extensions = load("i1_ext_operations", "workflow/scripts/extensions/operations.py")
mag = load("i1_mag_operations", "workflow/scripts/mag/operations.py")
acceptance = load("i1_acceptance", "scripts/acceptance.py")
STAGES = load_stages(ROOT, MODULES)
ENABLED = ["qc", "crispr", "mag_quality"]


def produce(run):
    """Status records as each producer writes them, recorded as completed products; their paths."""
    paths = []
    qc = run / "results/qc/S1/status.json"  # lib/states.py: `state`
    qc.parent.mkdir(parents=True)
    qc.write_text(json.dumps({"output_schema_version": 1, "state": "completed"}))
    paths.append(qc)
    # crispr: MinCED found arrays in S1, none in S2; the shared spacer search found a match.
    for sample, word in (("S1", "completed"), ("S2", "no_spacers_detected"), ("shared", "completed")):
        path = run / "results/crispr" / sample / "status.json"
        path.parent.mkdir(parents=True)
        extensions.state(path, word, spacers=0)
        paths.append(path)
    # mag_quality: the selection step's record, delivered unchanged.
    directory = run / "results/mag_quality"
    directory.mkdir(parents=True)
    mag.write_status(directory, "selected", genomes=2)
    paths.append(directory / "status.json")
    record_products(SimpleNamespace(run=run), paths)
    return paths


def finished_run(tmp_path, release):  # noqa: F811
    run = tmp_path / "proj/runs/one"
    config = {"modules": {name: {"enabled": True, "parameters": {}} for name in ENABLED}}
    attempt = begin_attempt(run, IDENTITY, config, release)
    paths = produce(run)
    record_targets(run, attempt, STAGES, [str(path) for path in paths], ENABLED)
    finish_attempt(run, attempt, "succeeded")
    return run


def test_status_json_reads_the_status_key_of_crispr_and_mag_records(tmp_path, release):  # noqa: F811
    report = build_report(finished_run(tmp_path, release))
    assert validate(report) == []
    assert report["modules"] == {
        "qc": "completed",
        "crispr": "mixed: completed=2, no_hits=1",
        "mag_quality": "completed",
    }


def test_stage_acceptance_accepts_modules_that_write_status(tmp_path, release):  # noqa: F811
    run = finished_run(tmp_path, release)
    _, record = accept_stage(run, "mags", write=False)
    states = {name: item["status"] for name, item in record["modules"].items()}
    assert states == {
        "qc": "completed",
        "crispr": "mixed: completed=2, no_hits=1",
        "mag_quality": "completed",
    }
    assert acceptance.main(["--run", str(run), "--stage", "mags", "--dry-run"]) == 0


def test_state_wins_when_a_record_has_both_keys():
    assert status.recorded_state({"state": "completed", "status": "no_matches"}) == "completed"
    assert status.recorded_state({"state": "no_candidates", "status": "completed"}) == "empty_candidates"
    assert status.recorded_state({"status": "no_qualifying_genomes"}) == "filtered_all"


def test_a_record_without_a_known_word_stays_unreadable(tmp_path, release):  # noqa: F811
    for record in ({"status": "something_else"}, {"schema_version": 1}, {"state": "selected"}, None):
        with pytest.raises(ValueError):
            status.recorded_state(record)
    run = finished_run(tmp_path, release)
    (run / "results/mag_quality/status.json").write_text(json.dumps({"status": "something_else"}))
    assert build_report(run)["modules"]["mag_quality"] == "unreadable"
