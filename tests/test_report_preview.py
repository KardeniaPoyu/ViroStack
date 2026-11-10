"""Offline report preview: default rule output and separate read-only preview."""

import hashlib, importlib.util, json, subprocess, sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "workflow/scripts/control/report.py"
spec = importlib.util.spec_from_file_location("report_preview", SCRIPT)
report = importlib.util.module_from_spec(spec)
spec.loader.exec_module(report)


def write_json(path, value):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value))


def failed_run(tmp_path, release=None):
    run = tmp_path / "project/runs/failed-001"
    write_json(
        run / "provenance/run.json",
        {
            "scientific_identity": {
                "modules": {"assembly": {}, "viral_catalog": {}},
                "databases": {"toy": {"version": "1", "content_identity": "sha256:abc"}},
            }
        },
    )
    write_json(run / "provenance/latest-attempt.json", {"attempt": "a1", "state": "failed"})
    record = {"state": "failed"}
    if release is not None:
        record["release"] = str(release)
    write_json(run / "provenance/attempts/a1/record.json", record)
    write_json(
        run / "provenance/products.json",
        {
            "files": {
                "results/viral_catalog/catalog.tsv": "sha256:x",
                "results/viral_catalog/gone.tsv": "sha256:y",
            }
        },
    )
    write_json(run / "results/viral_catalog/status.json", {"state": "complete"})
    (run / "results/viral_catalog/catalog.tsv").write_text("id\tlen\nv1\t10\n")
    (run / "results/viral_catalog/extra.tsv").write_text("id\nv2\n")
    (run / "logs").mkdir(parents=True)
    (run / "logs/a.log").write_text("boom\n")
    return run


def snapshot(root):
    return {
        str(p.relative_to(root)): hashlib.sha256(p.read_bytes()).hexdigest() if p.is_file() else "dir"
        for p in sorted(root.rglob("*"))
    }


def test_preview_leaves_source_run_unchanged_and_reports_states(tmp_path):
    run = failed_run(tmp_path)
    before = snapshot(run)
    out = tmp_path / "support/case-001/preview"
    page = report.render(run, output_dir=out)
    assert page == out.resolve() / "index.html" and snapshot(run) == before
    text = page.read_text()
    assert "Latest attempt: failed" in text
    assert "unknown (no readable module status file)" in text  # assembly has no module-level status
    assert (
        "results/viral_catalog/gone.tsv" in text
        and "1 missing" in text
        and "2 present without a receipt entry" in text
    )
    assert "sha256:abc" in text


def test_preview_tolerates_release_outside_run(tmp_path):
    release = tmp_path / "releases/r1"
    write_json(release / "release.json", {"release_id": "r1"})
    run = failed_run(tmp_path, release)
    page = report.render(run, output_dir=tmp_path / "preview")
    assert "release.json" in page.read_text()


def test_default_report_tolerates_release_outside_run(tmp_path):
    release = tmp_path / "releases/r1"
    write_json(release / "release.json", {"release_id": "r1"})
    run = failed_run(tmp_path, release)
    page = report.render(run)
    assert page == run / "report/index.html" and "../results/viral_catalog/catalog.tsv" in page.read_text()


@pytest.mark.parametrize("where", ["inside_run", "run_parent", "inside_repo", "existing", "relative"])
def test_preview_destination_must_be_new_and_separate(tmp_path, where):
    run = failed_run(tmp_path)
    existing = tmp_path / "exists"
    existing.mkdir()
    target = {
        "inside_run": run / "preview",
        "run_parent": run.parent,
        "inside_repo": ROOT / "tmp-preview-should-not-exist",
        "existing": existing,
        "relative": Path("relative/preview"),
    }[where]
    before = snapshot(run)
    with pytest.raises(ValueError):
        report.render(run, output_dir=target)
    assert snapshot(run) == before and not (ROOT / "tmp-preview-should-not-exist").exists()


def test_cli_preview(tmp_path):
    run = failed_run(tmp_path)
    out = tmp_path / "cli-preview"
    result = subprocess.run(
        [sys.executable, str(SCRIPT), "--run", str(run), "--output-dir", str(out)],
        capture_output=True,
        text=True,
    )
    assert result.returncode == 0, result.stderr
    assert (out / "index.html").is_file() and not (run / "report").exists()
