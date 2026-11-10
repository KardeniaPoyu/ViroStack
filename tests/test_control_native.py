"""Use the real Snakemake parser rather than a mock DAG."""

import json
import shutil
import subprocess
import sys
from pathlib import Path

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow/scripts"))
from control.release import create_release
from control.diagnostics import create_case
from control.snapshot import freeze_configuration
from control.config import load_context

SNAKEMAKE = shutil.which("snakemake")


def report_project(tmp_path):
    project = tmp_path / "study"
    project.mkdir()
    (project / "samples.tsv").write_text("sample\nS1\n")
    config = {
        "schema_version": 1,
        "project": {"id": "study", "root": str(project)},
        "assay": "metagenome",
        "samples": "samples.tsv",
        "run": {"directory": "runs/one"},
        "modules": {"report": {"enabled": True}},
    }
    source = project / "config.yaml"
    source.write_text(yaml.safe_dump(config))
    return project, source


@pytest.mark.skipif(not SNAKEMAKE, reason="Snakemake controller is not installed")
def test_native_closed_target_cannot_execute(tmp_path):
    project, source = report_project(tmp_path)
    cmd = [
        SNAKEMAKE,
        "-s",
        str(ROOT / "workflow/Snakefile"),
        "--configfile",
        str(source),
        "--runtime-source-cache-path",
        str(tmp_path / "cache"),
        "--directory",
        str(tmp_path / "dry"),
        "--cores",
        "1",
        "-n",
        "assembly",
    ]
    result = subprocess.run(cmd, text=True, capture_output=True)
    assert result.returncode != 0
    assert "MissingRuleException" in result.stdout + result.stderr


@pytest.mark.skipif(not SNAKEMAKE, reason="Snakemake controller is not installed")
def test_frozen_native_report_run_and_private_case(tmp_path):
    project, source = report_project(tmp_path)
    release = create_release(ROOT, tmp_path / "releases")
    source = freeze_configuration(load_context(source, ROOT))
    run = project / "runs/one"
    cmd = [
        SNAKEMAKE,
        "-s",
        str(release / "workflow/Snakefile"),
        "--configfile",
        str(source),
        "--runtime-source-cache-path",
        str(tmp_path / "cache"),
        "--directory",
        str(run),
        "--cores",
        "1",
    ]
    result = subprocess.run(cmd, text=True, capture_output=True)
    assert result.returncode == 0, result.stdout + result.stderr
    assert (run / "report/index.html").exists()
    latest = json.loads((run / "provenance/latest-attempt.json").read_text())
    assert latest["state"] == "succeeded"
    assert not (run / ".writer").exists()
    case = create_case(project, run, "case-001")
    assert json.loads((case / "status.json").read_text())["phase"] == "succeeded"
    assert "Private project record" in (case / "summary.md").read_text()
    assert not list(case.rglob("*.fq*"))


@pytest.mark.skipif(not SNAKEMAKE, reason="Snakemake controller is not installed")
def test_unfrozen_native_execution_is_refused(tmp_path):
    project, source = report_project(tmp_path)
    cmd = [
        SNAKEMAKE,
        "-s",
        str(ROOT / "workflow/Snakefile"),
        "--configfile",
        str(source),
        "--runtime-source-cache-path",
        str(tmp_path / "cache"),
        "--directory",
        str(project / "runs/one"),
        "--cores",
        "1",
    ]
    result = subprocess.run(cmd, text=True, capture_output=True)
    assert result.returncode != 0
    assert "frozen release" in result.stdout + result.stderr


@pytest.mark.skipif(not SNAKEMAKE, reason="Snakemake controller is not installed")
def test_failure_hook_clears_guard_and_retry_archives_logs(tmp_path):
    project, source = report_project(tmp_path)
    cfg = yaml.safe_load(source.read_text())
    cfg["modules"]["report"]["parameters"] = {"max_rows": 0}
    source.write_text(yaml.safe_dump(cfg))
    release = create_release(ROOT, tmp_path / "releases")
    frozen = freeze_configuration(load_context(source, ROOT))
    run = project / "runs/one"
    command = [
        SNAKEMAKE,
        "-s",
        str(release / "workflow/Snakefile"),
        "--configfile",
        str(frozen),
        "--runtime-source-cache-path",
        str(tmp_path / "cache"),
        "--directory",
        str(run),
        "--cores",
        "1",
    ]
    first = subprocess.run(command, text=True, capture_output=True)
    assert first.returncode != 0, first.stdout + first.stderr
    previous = json.loads((run / "provenance/latest-attempt.json").read_text())
    assert previous["state"] == "failed" and not (run / ".writer").exists()
    second = subprocess.run(command, text=True, capture_output=True)
    assert second.returncode != 0
    assert json.loads((run / "provenance/latest-attempt.json").read_text())["attempt"] != previous["attempt"]
    assert (run / "provenance/attempts" / previous["attempt"] / "logs/report/render.log").is_file()
    assert not (run / ".writer").exists()


@pytest.mark.skipif(not SNAKEMAKE, reason="Snakemake controller is not installed")
def test_disabled_edit_keeps_identity_on_native_retry(tmp_path):
    project, source = report_project(tmp_path)
    release = create_release(ROOT, tmp_path / "releases")
    run = project / "runs/one"

    def execute(frozen):
        return subprocess.run(
            [
                SNAKEMAKE,
                "-s",
                str(release / "workflow/Snakefile"),
                "--configfile",
                str(frozen),
                "--runtime-source-cache-path",
                str(tmp_path / "cache"),
                "--directory",
                str(run),
                "--cores",
                "1",
            ],
            text=True,
            capture_output=True,
        )

    first = execute(freeze_configuration(load_context(source, ROOT)))
    assert first.returncode == 0, first.stdout + first.stderr
    (run / "report/index.html").unlink()
    cfg = yaml.safe_load(source.read_text())
    cfg["modules"]["qc"] = {"enabled": False, "parameters": {"min_length": 25}}
    # Use an actual template key so only the disabled module configuration changes.
    qc_defaults = yaml.safe_load((ROOT / "config/modules/qc.yaml").read_text())
    key = next(key for key, value in qc_defaults.items() if type(value) is int)
    cfg["modules"]["qc"]["parameters"] = {key: qc_defaults[key] + 1}
    source.write_text(yaml.safe_dump(cfg))
    second = execute(freeze_configuration(load_context(source, ROOT)))
    assert second.returncode == 0, second.stdout + second.stderr


def test_snapshot_detects_sample_modification(tmp_path):
    from control.snapshot import verify_configuration
    from control.identity import IdentityError

    project, source = report_project(tmp_path)
    frozen = freeze_configuration(load_context(source, ROOT))
    samples = frozen.parent / "samples.tsv"
    samples.chmod(0o644)
    samples.write_text("sample\nChanged\n")
    with pytest.raises(IdentityError, match="configuration changed"):
        verify_configuration(frozen)


@pytest.mark.skipif(not SNAKEMAKE, reason="Snakemake controller is not installed")
def test_cli_check_reports_lazy_qc_reads_and_plan_allows_inspection(tmp_path):
    project, source = report_project(tmp_path)
    (project / "samples.tsv").write_text("sample\tread1\tread2\nS1\tr1.fq\tr2.fq\n")
    cfg = yaml.safe_load(source.read_text())
    cfg["modules"] = {"qc": {"enabled": True}}
    source.write_text(yaml.safe_dump(cfg))
    cli = [sys.executable, str(ROOT / "scripts/pipeline.py")]
    checked = subprocess.run(cli + ["check", "--config", str(source)], text=True, capture_output=True)
    assert checked.returncode == 2, checked.stdout + checked.stderr
    assert str(project / "r1.fq") in checked.stdout
    assert str(project / "r2.fq") in checked.stdout
    (project / "r1.fq").write_text("@a\nA\n+\n!\n")
    (project / "r2.fq").write_text("@b\nA\n+\n!\n")
    planned = subprocess.run(cli + ["plan", "--config", str(source)], text=True, capture_output=True)
    assert planned.returncode == 0, planned.stdout + planned.stderr
    assert "qc_reads" in planned.stdout + planned.stderr


def test_snapshot_manifest_cannot_drop_source_asset_commitment(tmp_path):
    from control.snapshot import verify_configuration
    from control.identity import IdentityError

    project, source = report_project(tmp_path)
    frozen = freeze_configuration(load_context(source, ROOT))
    manifest = frozen.parent / "configuration.json"
    manifest.chmod(0o644)
    record = json.loads(manifest.read_text())
    record["source_assets"] = {"/unverified/source": {"main.py": "forged"}}
    manifest.write_text(json.dumps(record))
    with pytest.raises(IdentityError, match="identity mismatch"):
        verify_configuration(frozen)


@pytest.mark.skipif(not SNAKEMAKE, reason="Snakemake controller is not installed")
def test_global_imgvr_plan_needs_no_samples(tmp_path):
    project, source = report_project(tmp_path)
    (project / "catalog.fna").write_text(">v1\nACGT\n")
    (project / "imgvr").mkdir()
    (project / "databases.yaml").write_text(yaml.safe_dump({"imgvr": {"path": "imgvr", "version": "test"}}))
    cfg = yaml.safe_load(source.read_text())
    cfg.update(
        {
            "samples": None,
            "inputs": {"viral_catalog": "catalog.fna"},
            "databases": "databases.yaml",
            "modules": {"viral_annotation": {"enabled": True, "parameters": {"tools": {"imgvr": True}}}},
        }
    )
    source.write_text(yaml.safe_dump(cfg))
    ctx = load_context(source, ROOT)
    frozen = freeze_configuration(ctx)
    assert load_context(frozen, ROOT).samples == []
    result = subprocess.run(
        [
            SNAKEMAKE,
            "-s",
            str(ROOT / "workflow/Snakefile"),
            "--configfile",
            str(frozen),
            "--runtime-source-cache-path",
            str(tmp_path / "cache"),
            "--directory",
            str(tmp_path / "dry"),
            "--cores",
            "1",
            "-n",
        ],
        text=True,
        capture_output=True,
    )
    assert result.returncode == 0, result.stdout + result.stderr
    assert "viral_annotation_tool" in result.stdout + result.stderr
    assert not (project / "runs/one").exists()


@pytest.mark.skipif(not SNAKEMAKE, reason="Snakemake controller is not installed")
def test_report_executes_with_null_samples(tmp_path):
    project, source = report_project(tmp_path)
    cfg = yaml.safe_load(source.read_text())
    cfg["samples"] = None
    source.write_text(yaml.safe_dump(cfg))
    release = create_release(ROOT, tmp_path / "releases")
    frozen = freeze_configuration(load_context(source, ROOT))
    result = subprocess.run(
        [
            SNAKEMAKE,
            "-s",
            str(release / "workflow/Snakefile"),
            "--configfile",
            str(frozen),
            "--runtime-source-cache-path",
            str(tmp_path / "cache"),
            "--directory",
            str(project / "runs/one"),
            "--cores",
            "1",
        ],
        text=True,
        capture_output=True,
    )
    assert result.returncode == 0, result.stdout + result.stderr
    assert (project / "runs/one/report/index.html").exists()


@pytest.mark.skipif(not SNAKEMAKE, reason="Snakemake controller is not installed")
@pytest.mark.parametrize("dryrun", [False, True])
def test_native_config_override_cannot_bypass_snapshot(tmp_path, dryrun):
    project, source = report_project(tmp_path)
    release = create_release(ROOT, tmp_path / "releases")
    frozen = freeze_configuration(load_context(source, ROOT))
    run = project / "runs/one"
    command = [
        SNAKEMAKE,
        "-s",
        str(release / "workflow/Snakefile"),
        "--configfile",
        str(frozen),
        "--runtime-source-cache-path",
        str(tmp_path / "cache"),
        "--directory",
        str(run),
        "--cores",
        "1",
        "--config",
        "assay=virome",
    ]
    if dryrun:
        command.append("--dry-run")
    result = subprocess.run(command, text=True, capture_output=True)
    assert result.returncode != 0
    assert "config overrides are not supported" in result.stdout + result.stderr
    assert not (run / "provenance/run.json").exists()


@pytest.mark.skipif(not SNAKEMAKE, reason="Snakemake controller is not installed")
@pytest.mark.parametrize("flag", ["-n", "-np"])
def test_native_dry_run_needs_no_hooks_or_platform(tmp_path, flag):
    project, source = report_project(tmp_path)
    result = subprocess.run(
        [
            SNAKEMAKE,
            "-s",
            str(ROOT / "workflow/Snakefile"),
            "--configfile",
            str(source),
            "--runtime-source-cache-path",
            str(tmp_path / "cache"),
            "--directory",
            str(project / "runs/one"),
            "--cores",
            "1",
            flag,
        ],
        text=True,
        capture_output=True,
    )
    assert result.returncode == 0, result.stdout + result.stderr
    assert not (project / "runs/one/provenance/run.json").exists()
