"""`pipeline.py export`: the submission package written from a run's own records."""

import csv
import importlib.util
import json
import sys
from pathlib import Path
from types import SimpleNamespace

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow/scripts"))
from control.export import write_export  # noqa: E402
from control.products import record_products  # noqa: E402

spec = importlib.util.spec_from_file_location("test_methods_fixture", ROOT / "tests/test_methods.py")
methods_tests = importlib.util.module_from_spec(spec)
spec.loader.exec_module(methods_tests)


def test_export_writes_methods_databases_audit_and_supplementary(tmp_path):
    run = methods_tests.fake_run(tmp_path, enable_all=False)
    table = run / "results/viral_abundance/votu_tpm.tsv"
    table.parent.mkdir(parents=True)
    table.write_text("vOTU\tS1\nv1\t1000000\n")
    out = tmp_path / "export"
    record_products(SimpleNamespace(run=run), [run / "results"])  # receipts, as a finished attempt records
    written = write_export(run, out, ROOT)
    assert all(path.exists() for path in written)
    databases = list(csv.DictReader((out / "databases.tsv").open(), delimiter="\t"))
    assert databases == [{"database": "checkv", "version": "v1.5", "content_identity": "c" * 64}]
    manifest = list(csv.DictReader((out / "supplementary/manifest.tsv").open(), delimiter="\t"))
    assert [row["source"] for row in manifest] == ["results/viral_abundance/votu_tpm.tsv"]
    assert (out / "supplementary" / manifest[0]["file"]).read_text() == table.read_text()
    assert json.loads((out / "audit/audit.json").read_text())["findings"]
    assert "[accessions]" in (out / "data-availability.md").read_text()


def test_export_copies_paper_tables_and_names_no_local_path(tmp_path):
    run = methods_tests.fake_run(tmp_path, enable_all=False)
    for relative in (
        "results/host_prediction/virus_host_evidence.tsv",
        "results/amg_evidence/votu_summary.tsv",
        "results/mag_catalog/mag_quality.tsv",
    ):
        table = run / relative
        table.parent.mkdir(parents=True, exist_ok=True)
        table.write_text("id\tvalue\nx\t1\n")
    out = tmp_path / "export"
    record_products(SimpleNamespace(run=run), [run / "results"])  # receipts, as a finished attempt records
    write_export(run, out, ROOT)
    manifest = list(csv.DictReader((out / "supplementary/manifest.tsv").open(), delimiter="\t"))
    assert {row["source"] for row in manifest} == {
        "results/host_prediction/virus_host_evidence.tsv",
        "results/amg_evidence/votu_summary.tsv",
        "results/mag_catalog/mag_quality.tsv",
    }
    # A submission package must not publish the machine's directory layout.
    for path in (out / "audit/audit.json", out / "audit/audit.md", out / "methods/methods.md"):
        assert str(tmp_path) not in path.read_text(), path
    assert json.loads((out / "audit/audit.json").read_text())["run"] == run.name
