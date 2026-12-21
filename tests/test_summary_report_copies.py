"""The old result_summary report paths are byte copies of lifestyle_summary and host_summary.

Owner decisions 2026-12-21: the old writer is gone. When a report branch has sources, its module must
run (CFG025 otherwise) and the old files are copies of the module's products; host rows take the
module's values (`iphop:default`, the CrisprOpenDB method text).
"""

import json
import runpy
import shutil
import subprocess
import sys
from pathlib import Path

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow/scripts"))
from lib.content_hash import file_sha256  # noqa: E402
from lib.tables import read_tsv  # noqa: E402

PUBLISH = ROOT / "modules/result_summary/scripts/publish_summary_reports.py"
HOST = ROOT / "modules/host_summary/scripts/summarize.py"
REPORTS = {
    "lifestyle": ("lifestyle_by_sample.tsv", "lifestyle_summary.tsv"),
    "host": ("host_coupling.tsv", "host_coupling_aggregates.tsv"),
}


def handoff(tmp_path, out, *, catalog_sequences=2):
    out.mkdir()
    (out / "annotation.tsv").write_text("votu\tlength\r\nv1\t4\r\nv2\t4\r\n")
    (out / "abundance.tsv").write_text("sample_id\tvotu\ttpm\nS1\tv1\t2\nS1\tv2\t0\n")
    path = tmp_path / "handoff.json"
    status = {"output_schema_version": 1, "state": "completed", "catalog_sequences": catalog_sequences}
    status.update(abundance="completed", abundance_origin="this_run", abundance_policy="primary")
    status.update(lifestyle="disabled", host="disabled")
    path.write_text(
        json.dumps(
            {
                "status": list(status.items()),
                "input_sha256": {
                    name: file_sha256(out / name) for name in ("annotation.tsv", "abundance.tsv")
                },
            }
        )
    )
    return path


def products(root):
    root.mkdir()
    copies = {}
    for branch, names in REPORTS.items():
        copies[branch] = {}
        for name in names:
            path = root / name
            path.write_bytes(f"module product {name}\r\nrow\twith\ttabs\n".encode())
            copies[branch][name] = str(path)
    return copies


def publish(handoff_path, out, copies):
    return subprocess.run(
        [
            sys.executable,
            str(PUBLISH),
            "--handoff",
            str(handoff_path),
            "--outdir",
            str(out),
            "--copies",
            json.dumps(copies),
        ],
        capture_output=True,
        text=True,
    )


def test_old_report_paths_are_byte_copies_of_the_module_products(tmp_path):
    out = tmp_path / "result_summary"
    record = handoff(tmp_path, out)
    copies = products(tmp_path / "modules")
    result = publish(record, out, copies)
    assert result.returncode == 0, result.stderr
    for files in copies.values():
        for name, path in files.items():
            assert (out / name).read_bytes() == Path(path).read_bytes()
    status = json.loads((out / "status.json").read_text())
    assert (status["lifestyle"], status["host"]) == ("completed", "completed")


def test_a_branch_without_a_copy_is_an_empty_disabled_table(tmp_path):
    out = tmp_path / "result_summary"
    record = handoff(tmp_path, out)
    copies = products(tmp_path / "modules")
    result = publish(record, out, {"host": copies["host"]})
    assert result.returncode == 0, result.stderr
    assert read_tsv(out / "lifestyle_summary.tsv")[1] == []
    assert (out / "host_coupling.tsv").read_bytes() == Path(copies["host"]["host_coupling.tsv"]).read_bytes()
    status = json.loads((out / "status.json").read_text())
    assert (status["lifestyle"], status["host"]) == ("disabled", "completed")


def test_an_empty_catalog_keeps_the_copied_branch_empty_candidates(tmp_path):
    out = tmp_path / "result_summary"
    record = handoff(tmp_path, out, catalog_sequences=0)
    result = publish(record, out, products(tmp_path / "modules"))
    assert result.returncode == 0, result.stderr
    assert json.loads((out / "status.json").read_text())["host"] == "empty_candidates"


def test_copies_must_name_every_file_of_their_branch(tmp_path):
    out = tmp_path / "result_summary"
    record = handoff(tmp_path, out)
    copies = products(tmp_path / "modules")
    copies["host"].pop("host_coupling_aggregates.tsv")
    result = publish(record, out, copies)
    assert result.returncode != 0 and "host: report copies must name" in result.stderr
    assert not (out / "status.json").exists()


def recipe_project(tmp_path):
    api = runpy.run_path(str(ROOT / "scripts/plan_fingerprint.py"))
    config = api["make_project"](tmp_path, api["scenarios"]()["recipe/reads-to-virome-ecology"])
    return api, config


@pytest.mark.skipif(not shutil.which("snakemake"), reason="Snakemake unavailable")
def test_plan_copies_the_old_reports_from_the_enabled_modules(tmp_path):
    api, config = recipe_project(tmp_path)
    result = api["dry_run"](config, tmp_path)
    assert result.returncode == 0, result.stdout + result.stderr
    publish_job = result.stdout.split("rule publish_summary_legacy_reports:", 1)[1].split("\n\n", 1)[0]
    assert "results/lifestyle_summary/lifestyle_by_sample.tsv" in publish_job
    assert "results/host_summary/host_coupling_aggregates.tsv" in publish_job
    assert "--copies" in result.stdout


@pytest.mark.skipif(not shutil.which("snakemake"), reason="Snakemake unavailable")
@pytest.mark.parametrize("module", ["lifestyle_summary", "host_summary"])
def test_plan_stops_when_the_module_of_a_selected_report_is_off(tmp_path, module):
    api, config = recipe_project(tmp_path)
    settings = yaml.safe_load(config.read_text())
    settings["modules"][module] = {"enabled": False}
    config.write_text(yaml.safe_dump(settings))
    result = api["dry_run"](config, tmp_path)
    assert result.returncode != 0
    assert f"enable modules.{module}" in result.stdout + result.stderr
