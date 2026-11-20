"""Saved-result fixtures for the separate AMG report owner."""

import json
from pathlib import Path
import runpy
import shutil
import subprocess
import sys

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]
MODULE = ROOT / "modules/amg_summary/scripts/report.py"
sys.path.insert(0, str(ROOT / "workflow/scripts"))
from lib.content_hash import file_sha256  # noqa: E402
from lib.tables import read_tsv  # noqa: E402

REPORTS = {
    "amg-context": ("amg_context.tsv", "amg_carrier_abundance.tsv"),
    "amg-summary": ("amg_tier_summary.tsv", "amg_ko_summary.tsv"),
    "amg-host": ("amg_host_summary.tsv",),
}


@pytest.mark.parametrize("mode", tuple(REPORTS))
@pytest.mark.parametrize("empty", [False, True])
def test_compatibility_api_reproduces_previous_tables_and_status(tmp_path, mode, empty):
    fixture = runpy.run_path(str(ROOT / "tests/test_result_extensions.py"))
    inputs = fixture["fixture"](tmp_path)
    annotation, abundance, state, sources, amg, dram = inputs
    if empty:
        amg.write_text(amg.read_text().splitlines()[0] + "\n")
    legacy, output = fixture["run"](mode, tmp_path, inputs)
    assert legacy.returncode == 0, legacy.stdout + legacy.stderr
    projected = tmp_path / "module"
    report = runpy.run_path(str(MODULE))
    report["compatibility_report"](
        mode,
        fixture["read"](annotation),
        fixture["read"](abundance),
        json.loads(state.read_text()),
        {row["source"]: row["state"] for row in fixture["read"](sources)},
        projected,
        amg=fixture["read"](amg),
        dram=fixture["read"](dram),
    )
    names = {*REPORTS[mode], f"{mode}_status.json"}
    assert {path.name for path in projected.iterdir()} == names
    for name in names:
        assert (output / name).read_bytes() == (projected / name).read_bytes()


def bundle(root, value="4"):
    root.mkdir()
    files = {}
    for role in ("counts", "tpm", "rpkm", "mean_depth"):
        path = root / f"{role}.tsv"
        path.write_text(f"vOTU\tS1\nv1\t{value}\nv2\t0\n")
        files[role] = str(path)
    manifest = root / "set.json"
    manifest.write_text(
        json.dumps(
            {
                "metadata": {
                    "policy": "fixture",
                    "sample_ids": ["S1"],
                    "file_sha256": {role: file_sha256(path) for role, path in files.items()},
                },
                "files": {key: Path(path).name for key, path in files.items()},
            }
        )
    )
    return {"manifest": str(manifest), **files}


def saved_report(tmp_path):
    path = tmp_path / "reported_hosts.tsv"
    path.write_text(
        "votu\tcandidate_host_consensus\tconsensus_status\nv1\treport-from-file\tsupported\nv2\t\tinsufficient_evidence\n"
    )
    return path


@pytest.mark.parametrize("value", ["4", "9"])
def test_typed_hosts_uses_only_saved_labels_and_checks_the_abundance(tmp_path, value):
    fixture = runpy.run_path(str(ROOT / "tests/test_result_extensions.py"))
    _, _, _, _, amg, _ = fixture["fixture"](tmp_path)
    files = bundle(tmp_path / "bundle", value=value)
    consensus = saved_report(tmp_path)
    original = {
        path: path.read_bytes() for path in (consensus, amg, *(Path(path) for path in files.values()))
    }
    out = tmp_path / "projected"
    completed = subprocess.run(
        [
            sys.executable,
            "-B",
            str(MODULE),
            "hosts",
            "--abundance-set",
            json.dumps(files),
            "--amg",
            str(amg),
            "--host-consensus",
            str(consensus),
            "--outdir",
            str(out),
        ],
        capture_output=True,
        text=True,
        timeout=30,
    )
    assert {path: path.read_bytes() for path in original} == original
    if value != "4":
        assert completed.returncode != 0 and "abundance disagree for v1" in completed.stderr
        assert not out.exists()
        return
    assert completed.returncode == 0, completed.stdout + completed.stderr
    (row,) = read_tsv(out / "amg_host_summary.tsv")[1]
    assert row["candidate_host"] == "report-from-file" and row["abundance_check"] == "aggregate_only"


@pytest.mark.skipif(not shutil.which("snakemake"), reason="Snakemake unavailable")
@pytest.mark.parametrize("manifest_only", [False, True])
def test_saved_product_plan_has_only_the_three_report_jobs(tmp_path, manifest_only):
    planner = runpy.run_path(str(ROOT / "scripts/plan_fingerprint.py"))
    fixture = runpy.run_path(str(ROOT / "tests/test_result_extensions.py"))
    _, _, _, _, amg, dram = fixture["fixture"](tmp_path)
    hosts = saved_report(tmp_path)
    config = planner["make_project"](
        tmp_path,
        {
            "amg_summary": {
                "enabled": True,
                "parameters": {
                    "amg": str(amg),
                    "dramv": str(dram),
                    "host_consensus": str(hosts),
                    "context": True,
                    "tiers": True,
                    "hosts": True,
                },
            },
        },
    )
    files = bundle(tmp_path / "bundle")
    body = yaml.safe_load(config.read_text())
    binding = {"manifest": files["manifest"]} if manifest_only else files
    body["inputs"]["products"] = {"saved_abundance": {"type": "abundance_set@1", "files": binding}}
    config.write_text(yaml.safe_dump(body))
    plan = planner["dry_run"](config, tmp_path)
    assert plan.returncode == 0, plan.stdout + plan.stderr
    jobs = planner["parse_jobs"](plan.stdout, lambda text: text)
    assert {job["rule"] for job in jobs} == {
        "all",
        "summarize_amg_context",
        "summarize_amg_tiers",
        "summarize_amg_saved_hosts",
    }
    for job in jobs:
        if job["rule"] != "all":
            assert set(files.values()) <= set(job["input"])
