"""`scripts/acceptance.py` checks a finished run's result tables and never writes into the run."""

import importlib.util
import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("acceptance", ROOT / "scripts/acceptance.py")
acceptance = importlib.util.module_from_spec(spec)
spec.loader.exec_module(acceptance)

MODULES = ("result_summary", "viral_abundance", "viral_catalog")
ANNOTATION = [
    "votu",
    "iphop_host_lineage",
    "iphop_confidence_score",
    "iphop_candidate_count",
    "iphop_candidates",
    "imgvr_qcov",
    "imgvr_scov",
]


def table(path, fields, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join("\t".join(map(str, row)) for row in [fields, *rows]) + "\n")


def fake_run(tmp_path, bad=False):
    """A finished run with three vOTUs and two samples; ``bad`` plants one iPHoP and one IMG/VR error."""
    run = tmp_path / "project/runs/run-001"
    attempt = run / "provenance/attempts/a1"
    attempt.mkdir(parents=True)
    samples = tmp_path / "samples.tsv"
    table(samples, ["sample"], [["S1"], ["S2"]])
    external = tmp_path / "proteins.faa"
    external.write_text(">p1\nMK\n")
    effective = {
        "modules": {name: {"enabled": True, "parameters": {}} for name in MODULES},
        "samples": str(samples),
        "inputs": {"proteins": str(external)},
    }
    (attempt / "effective-config.json").write_text(json.dumps(effective))
    (attempt / "record.json").write_text(
        json.dumps({"attempt": "a1", "state": "succeeded", "started": "2026-01-01T00:00:00Z"})
    )
    identity = {
        "environments": {"blast": {"conda": [{"name": "blast", "version": "2.16.0"}]}},
        "databases": {"imgvr": {"version": "v4.1", "content_identity": "c" * 64}},
        "input_contents": [acceptance.file_hash(external)],
    }
    (run / "provenance/run.json").write_text(
        json.dumps({"identity": "f" * 64, "scientific_identity": identity})
    )
    results = run / "results"
    for name in MODULES:
        (results / name).mkdir(parents=True)
        (results / name / "status.json").write_text(json.dumps({"state": "succeeded"}))
    (results / "viral_catalog/representatives.fna").write_text(">v1 x\nACGT\n>v2\nACGT\n>v3\nACGT\n")
    table(
        results / "result_summary/annotation.tsv",
        ANNOTATION,
        [
            # the best score must be the maximum candidate score: 80 is not the maximum when bad
            ["v1", "g__A", "80" if bad else "95.5", "2", "d__B;g__A (80) | d__B;g__C (95.5)", "0.9", "1"],
            ["v2", "g__A", "91", "1", "d__B;g__A (91)", "1.7" if bad else "0.7", "0.2"],
            ["v3", "", "", "0", "", "", ""],
        ],
    )
    table(
        results / "result_summary/abundance.tsv",
        ["sample_id", "sample", "votu", "tpm"],
        [[s, s, v, 1] for s in ("S1", "S2") for v in ("v1", "v2", "v3")],
    )
    table(
        results / "result_summary/extensions/host_consensus.tsv",
        ["votu", "candidate_host_consensus", "consensus_status", "source_count"],
        [["v1", "g__A", "agree", 2], ["v2", "", "none", 0]],
    )
    table(results / "viral_abundance/votu_tpm.tsv", ["votu", "S1", "S2"], [["v1", 1, 2], ["v2", 0, 3]])
    bench = run / "logs/result_summary/build.benchmark.tsv"
    table(bench, ["s", "h:m:s", "max_rss"], [["12.5", "0:00:12", "100.0"]])
    (run / "provenance/products.json").write_text(
        json.dumps({"files": {"results/result_summary/annotation.tsv": {"sha256": "0" * 64, "size": 1}}})
    )
    return run


def snapshot(run):
    return {str(p.relative_to(run)): p.stat().st_mtime_ns for p in sorted(run.rglob("*"))}


def failed(report):
    return {(item["check"], item["module"]) for item in report["checks"] if item["state"] == "FAIL"}


def test_a_clean_run_passes_and_nothing_is_written_into_the_run(tmp_path, capsys):
    run = fake_run(tmp_path)
    before = snapshot(run)
    out = tmp_path / "report.json"
    assert acceptance.main(["--run", str(run), "--json", str(out)]) == 0
    assert snapshot(run) == before
    report = json.loads(out.read_text())
    assert failed(report) == set() and report["summary"]["PASS"] >= 9
    text = capsys.readouterr().out
    assert "Evidence draft (DRAFT" in text and "remaining limits:" in text
    assert "build: 1 job(s), 12.5 s total" in text and "database imgvr: version v4.1" in text
    assert "input size: 2 samples, 3 catalog vOTUs" in text


def test_a_bad_iphop_row_and_an_out_of_range_coverage_fail_and_only_those(tmp_path):
    run = fake_run(tmp_path, bad=True)
    before = snapshot(run)
    out = tmp_path / "report.md"
    assert acceptance.main(["--run", str(run), "--output", str(out)]) == 1
    assert snapshot(run) == before
    report = acceptance.build_report(run)
    assert failed(report) == {
        ("iphop_best_score_is_max_candidate", "result_summary"),
        ("imgvr_coverage_in_unit_interval", "result_summary"),
    }
    by_check = {item["check"]: item for item in report["checks"] if item["state"] == "FAIL"}
    assert by_check["iphop_best_score_is_max_candidate"]["examples"] == [
        "v1: iphop_confidence_score 80, max candidate 95.5"
    ]
    assert by_check["imgvr_coverage_in_unit_interval"]["examples"] == ["v2: imgvr_qcov=1.7"]
    assert "| FAIL | result_summary | imgvr_coverage_in_unit_interval |" in out.read_text()


def test_other_invariants_fail_when_broken(tmp_path):
    run = fake_run(tmp_path)
    results = run / "results"
    (results / "viral_abundance/status.json").write_text(json.dumps({"state": "failed"}))
    table(results / "viral_abundance/votu_tpm.tsv", ["votu", "S1"], [["v9", 1]])
    table(
        results / "result_summary/extensions/host_consensus.tsv",
        ["votu", "candidate_host_consensus"],
        [["v1", "Not found"]],
    )
    with (results / "result_summary/annotation.tsv").open("a") as handle:
        handle.write("v1\t\t\t0\t\t\t\n")
    (tmp_path / "proteins.faa").write_text(">changed\nMK\n")
    assert failed(acceptance.build_report(run)) == {
        ("module_status", "viral_abundance"),
        ("abundance_votus_and_samples", "viral_abundance"),
        ("host_consensus_is_a_prediction", "result_summary"),
        ("annotation_one_row_per_votu", "result_summary"),
        ("external_inputs_match_recorded_sha256", "inputs"),
    }


def test_output_inside_the_run_is_refused(tmp_path, capsys):
    run = fake_run(tmp_path)
    before = snapshot(run)
    assert acceptance.main(["--run", str(run), "--output", str(run / "acceptance.md")]) == 2
    assert snapshot(run) == before and "never writes into a run" in capsys.readouterr().err


def test_a_missing_run_is_refused_on_the_command_line():
    done = subprocess.run(
        [sys.executable, str(ROOT / "scripts/acceptance.py"), "--run", str(ROOT / "no-such-run")],
        capture_output=True,
        text=True,
    )
    assert done.returncode == 2 and "IDN001" in done.stderr
