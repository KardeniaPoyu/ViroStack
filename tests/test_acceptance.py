"""`scripts/acceptance.py` checks a finished run's result tables and never writes into the run."""

import importlib.util
import json
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("acceptance", ROOT / "scripts/acceptance.py")
acceptance = importlib.util.module_from_spec(spec)
spec.loader.exec_module(acceptance)

from control.products import record_products  # noqa: E402

MODULES = ("result_summary", "viral_abundance", "viral_catalog")
BREADTH_FILTERED = {"default_policy": "breadth_filtered", "coverm_policies": []}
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
    # A run configured with breadth_filtered (before B3-D3): its consumers read the unprefixed matrices.
    effective["modules"]["viral_abundance"]["parameters"] = BREADTH_FILTERED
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
    table(
        results / "viral_abundance/votu_tpm.tsv",
        ["votu", "S1", "S2"],
        [["v1", 400000, 0], ["v2", 600000, 1000000]],
    )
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
    table(results / "viral_abundance/votu_tpm.tsv", ["votu", "S1"], [["v9", 1000000]])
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


EXTRA = ("catalog_quality", "viral_diversity", "amg_evidence")
NEW = {
    ("catalog_quality_rows_and_completeness", "catalog_quality"),
    ("alpha_one_row_per_sample", "viral_diversity"),
    ("bray_curtis_is_a_distance_matrix", "viral_diversity"),
    ("tpm_sums_and_zero_counts", "viral_abundance"),
    ("amg_genes_in_catalog_with_known_tier", "amg_evidence"),
}


def extended_run(tmp_path, bad=False):
    """The fabricated run with the optional modules enabled; ``bad`` breaks each new invariant once."""
    run = fake_run(tmp_path)
    config = run / "provenance/attempts/a1/effective-config.json"
    effective = json.loads(config.read_text())
    effective["modules"].update({name: {"enabled": True, "parameters": {}} for name in EXTRA})
    config.write_text(json.dumps(effective))
    results = run / "results"
    for name in EXTRA:
        (results / name).mkdir(parents=True)
        (results / name / "status.json").write_text(json.dumps({"state": "succeeded"}))
    table(
        results / "catalog_quality/quality_summary.tsv",
        ["contig_id", "contig_length", "completeness"],
        [["v1", 4, "140" if bad else "100"], ["v2", 4, "NA"], *([] if bad else [["v3", 4, "52.5"]])],
    )
    table(
        results / "viral_diversity/alpha.tsv",
        ["sample", "richness"],
        [["S1", 2], *([] if bad else [["S2", 1]])],
    )
    table(
        results / "viral_diversity/bray_curtis.tsv",
        ["sample", "S1", "S2"],
        [["S1", 0, 0.4], ["S2", "0.5" if bad else "0.4", 0]],
    )
    abundance = results / "viral_abundance"
    table(
        abundance / "votu_tpm.tsv",
        ["votu", "S1", "S2"],
        [["v1", 400000, 5 if bad else 0], ["v2", 600000, 1000000]],
    )
    table(abundance / "votu_rpkm.tsv", ["votu", "S1", "S2"], [["v1", 3, 0], ["v2", 2, 7]])
    table(
        abundance / "votu_counts_breadth_filtered.tsv", ["votu", "S1", "S2"], [["v1", 10, 0], ["v2", 20, 30]]
    )
    table(
        results / "amg_evidence/genes.tsv",
        ["scaffold", "gene_position", "evidence_tier"],
        [["v1", 1, "high_confidence"], ["v9" if bad else "v2", 3, "maybe" if bad else "review"]],
    )
    return run


def test_the_optional_module_checks_pass_on_a_consistent_run(tmp_path):
    report = acceptance.build_report(extended_run(tmp_path))
    assert failed(report) == set()
    passed = {(item["check"], item["module"]) for item in report["checks"] if item["state"] == "PASS"}
    assert NEW <= passed


def test_each_optional_module_check_fails_on_its_broken_table(tmp_path):
    run = extended_run(tmp_path, bad=True)
    before = snapshot(run)
    report = acceptance.build_report(run)
    assert snapshot(run) == before and failed(report) == NEW
    examples = {item["check"]: item["examples"] for item in report["checks"] if item["state"] == "FAIL"}
    assert examples["catalog_quality_rows_and_completeness"] == ["missing v3", "v1: completeness=140"]
    assert examples["alpha_one_row_per_sample"] == ["missing S2"]
    assert examples["bray_curtis_is_a_distance_matrix"] == ["S1,S2: 0.4 but S2,S1: 0.5"]
    assert examples["tpm_sums_and_zero_counts"] == [
        "S2: TPM sums to 1000005, expected 1e6 or 0",
        "v1 in S2: count 0 but TPM 5",
    ]
    assert examples["amg_genes_in_catalog_with_known_tier"] == [
        "v9: evidence_tier 'maybe'",
        "vOTU not in catalog: v9",
    ]


def test_the_new_checks_are_skipped_when_their_module_is_not_enabled(tmp_path):
    report = acceptance.build_report(fake_run(tmp_path))
    states = {item["check"]: item["state"] for item in report["checks"] if item["module"] in EXTRA}
    assert set(states.values()) == {"SKIP"} and len(states) == 4


def test_evidence_row_prints_one_draft_row_and_refuses_an_unknown_module(tmp_path, capsys):
    run = fake_run(tmp_path)
    before = snapshot(run)
    assert acceptance.main(["--run", str(run), "--evidence-row", "result_summary"]) == 0
    text = capsys.readouterr().out
    assert snapshot(run) == before and text.count("\n") == 1
    cells = [cell.strip() for cell in text.strip().strip("|").split(" | ")]
    assert len(cells) == 5 and cells[0] == "result_summary" and cells[1] == "L? (to decide)"
    assert "DRAFT from run `run-001`" in cells[2] and "2 samples, 3 catalog vOTUs" in cells[2]
    assert acceptance.main(["--run", str(run), "--evidence-row", "no_such_module"]) == 2
    assert "not an enabled module" in capsys.readouterr().err


NATIVE_MODULES = {
    "functional_annotation": {"diamond_databases": ["card", "sarg"]},
    "gene_sharing": {},
    "host_prediction": {"mode": "default"},
    "report": {},
}


def native_run(tmp_path, empty=False):
    run = fake_run(tmp_path)
    effective = run / "provenance/attempts/a1/effective-config.json"
    config = json.loads(effective.read_text())
    config["modules"].update(
        {name: {"enabled": True, "parameters": params} for name, params in NATIVE_MODULES.items()}
    )
    effective.write_text(json.dumps(config))

    functional = run / "results/functional_annotation"
    outputs = []
    for panel in ("card", "sarg"):
        status = functional / f"diamond/{panel}.status.tsv"
        table(status, ["database", "status"], [[panel, "no_query_sequences" if empty else "completed"]])
        hits = functional / f"diamond/{panel}.tsv"
        hits.write_text("")  # A search with no hits can deliver an empty raw table.
        outputs += [hits, status]
    (functional / "files.json").write_text(
        json.dumps({"state": "completed", "files": [product_info(path) for path in outputs]})
    )
    products = [functional / "files.json", *outputs]

    prediction = run / "results/host_prediction/prediction"
    (prediction / "native").mkdir(parents=True)
    outputs = []
    if not empty:
        for rank in ("genus", "genome"):
            output = prediction / f"native/Host_prediction_to_{rank}_m90.tsv"
            table(output, ["virus", "host"], [["v1", "h1"]])
            outputs.append(output)
    (prediction / "predictions.json").write_text(
        json.dumps(
            {
                "status": "no_viral_sequences" if empty else "completed",
                "files": [product_info(path) for path in outputs],
            }
        )
    )
    products += [prediction / "predictions.json", *outputs]

    receipt = run / "work/gene_sharing/accepted/vcontact3_accepted.json"
    receipt.parent.mkdir(parents=True)
    sharing_status = "no_candidates" if empty else "computed"
    receipt.write_text(json.dumps({"status": sharing_status}))
    sharing = run / "results/gene_sharing/summary"
    for name in ("query_assignments.tsv", "reference_assignments.tsv", "prediction_evidence.tsv"):
        table(sharing / name, ["votu"], [] if empty else [["v1"]])
    (sharing / "summary.json").write_text(
        json.dumps({"status": sharing_status, "manifest_sha256": acceptance.file_hash(receipt)})
    )
    products += list(sharing.iterdir())

    report = run / "report/index.html"
    report.parent.mkdir()
    report.write_text("<html>Report</html>")
    record_products(SimpleNamespace(run=run), products)
    return run


def product_info(path):
    return {"path": str(path), "size": path.stat().st_size, "sha256": acceptance.file_hash(path)}


@pytest.mark.parametrize("empty", [False, True])
def test_native_completion_evidence_passes_without_writing_into_the_run(tmp_path, empty):
    run = native_run(tmp_path, empty)
    before = snapshot(run)
    report = tmp_path / "acceptance.json"
    assert acceptance.main(["--run", str(run), "--json", str(report)]) == 0
    assert snapshot(run) == before
    actual = json.loads(report.read_text())
    assert failed(actual) == set()
    for name in NATIVE_MODULES.keys() - {"report"}:
        assert actual["modules"][name] == ("empty_candidates" if empty else "completed")
    assert actual["modules"]["report"] == "no status.json"
    assert any(item["module"] == "report" and "file only" in item["detail"] for item in actual["checks"])


def test_missing_configured_panel_fails_even_with_a_valid_delivery_receipt(tmp_path):
    run = native_run(tmp_path)
    manifest = run / "results/functional_annotation/files.json"
    data = json.loads(manifest.read_text())
    data["files"] = [item for item in data["files"] if not Path(item["path"]).name.startswith("sarg.")]
    manifest.write_text(json.dumps(data))
    record_products(SimpleNamespace(run=run), [manifest])
    assert failed(acceptance.build_report(run)) == {("module_status", "functional_annotation")}


@pytest.mark.parametrize(
    "relative, replacement, module",
    [
        ("results/host_prediction/prediction/predictions.json", "{", "host_prediction"),
        (
            "results/host_prediction/prediction/native/Host_prediction_to_genus_m90.tsv",
            None,
            "host_prediction",
        ),
        ("results/gene_sharing/summary/query_assignments.tsv", "votu\nv2\n", "gene_sharing"),
        ("work/gene_sharing/accepted/vcontact3_accepted.json", None, "gene_sharing"),
        ("report/index.html", "", "report"),
    ],
)
def test_incomplete_or_invalid_native_output_fails(tmp_path, relative, replacement, module):
    run = native_run(tmp_path)
    path = run / relative
    if replacement is None:
        path.unlink()
    else:
        path.write_text(replacement)
        if path.name == "predictions.json":
            record_products(
                SimpleNamespace(run=run), [path]
            )  # A matching checksum cannot fix malformed JSON.
    assert failed(acceptance.build_report(run)) == {("module_status", module)}


def test_both_host_modes_require_the_custom_prediction_receipt(tmp_path):
    run = native_run(tmp_path)
    path = run / "provenance/attempts/a1/effective-config.json"
    data = json.loads(path.read_text())
    data["modules"]["host_prediction"]["parameters"]["mode"] = "both"
    path.write_text(json.dumps(data))
    assert failed(acceptance.build_report(run)) == {("module_status", "host_prediction")}


def test_native_completion_evidence_does_not_override_a_failed_module_status(tmp_path):
    run = native_run(tmp_path)
    status = run / "results/host_prediction/status.json"
    status.write_text(json.dumps({"state": "failed"}))
    assert failed(acceptance.build_report(run)) == {("module_status", "host_prediction")}


def test_native_completion_evidence_requires_a_succeeded_attempt(tmp_path):
    run = native_run(tmp_path)
    attempt = run / "provenance/attempts/a1/record.json"
    data = json.loads(attempt.read_text())
    data["state"] = "failed"
    attempt.write_text(json.dumps(data))
    failures = failed(acceptance.build_report(run))
    assert ("attempt_succeeded", "run") in failures
    assert {("module_status", name) for name in NATIVE_MODULES} <= failures
