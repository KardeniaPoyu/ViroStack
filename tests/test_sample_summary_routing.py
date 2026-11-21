"""Normal DAG and saved-input compatibility for typed sample summaries."""

import json
import subprocess
import sys
from types import SimpleNamespace

import pytest

from test_sample_summary import ROOT, SNAKEMAKE, build, fastp, run_dag, status, write

from control.module_hooks import load_hooks
from control.product_bindings import Product
from lib.content_hash import file_sha256
from lib.states import write_status

KIND = "sample_features@1"
SUMMARY = ROOT / "modules/sample_summary"


def test_mixed_typed_and_unmigrated_views_preserve_historical_bytes(tmp_path):
    samples = ["sB", "sA"]
    results = tmp_path / "saved"
    reports, statuses = [], []
    for sample, before, after in zip(samples, (8, 0), (3, 0), strict=True):
        reports.append(fastp(results / "qc" / sample / "fastp.json", before, after, gc=0.02))
        statuses.append(status(results / "qc" / sample / "status.json", "succeeded"))
        write(
            results / "viral_detection" / sample / "sources.tsv",
            "candidate_id\tsource_tools\n" + ("c1\treader-a,reader-b\n" if after else ""),
        )
        status(
            results / "viral_detection" / sample / "status.json",
            "succeeded" if after else "no_candidates",
            tools=["reader-a", "reader-b"],
        )
    produced = tmp_path / "produced"
    subprocess.run(
        [
            sys.executable,
            str(ROOT / "modules/qc/scripts/project_sample_features.py"),
            "--samples",
            json.dumps(samples),
            "--outdir",
            str(produced),
            "--reports",
            *map(str, reports),
            "--statuses",
            *map(str, statuses),
        ],
        check=True,
    )
    imported_table = write(tmp_path / "external.tsv", "sample_id\tmeasurement\nsB\t0.0000\n")
    imported_status = tmp_path / "external.status.json"
    write_status(
        imported_status,
        "completed",
        origin="imported",
        sample_ids=samples,
        columns=[{"name": "measurement", "type": "number", "unit": "count", "nullable": True}],
        table_sha256=file_sha256(imported_table),
    )
    products = {
        "qc.sample_features": Product(
            "qc.sample_features",
            KIND,
            "this_run",
            {
                "table": str(produced / "sample_features.tsv"),
                "status": str(produced / "sample_features.status.json"),
            },
        ),
        "import.marker": Product(
            "import.marker",
            KIND,
            "imported",
            {"table": str(imported_table), "status": str(imported_status)},
        ),
    }
    ctx = SimpleNamespace(
        repo=ROOT, products=lambda kind: products.values(), product=lambda kind, name: products[name]
    )
    tables = ["qc", "candidate_support"]
    selected, views = load_hooks(SUMMARY / "hooks.py").sample_summary_bindings(ctx, tables)
    assert set(selected) == set(products)
    assert set(views) == {"qc"}
    skips = {"viral_quality": "disabled", "catalog": "disabled", "assembly": "unavailable"}
    common = [
        "--samples",
        json.dumps(samples),
        "--results",
        str(results),
        "--tables",
        *tables,
        "--skipped",
        json.dumps(skips),
    ]
    old, new = tmp_path / "old", tmp_path / "new"
    build.main([*common, "--output", str(old)])
    subprocess.run(
        [
            sys.executable,
            str(SUMMARY / "scripts/route_sample_summary.py"),
            *common,
            "--output",
            str(new),
            "--products",
            json.dumps(selected),
            "--legacy-views",
            json.dumps(views),
        ],
        check=True,
    )
    for file in ("qc.tsv", "candidate_support.tsv", "status.json"):
        assert (new / file).read_bytes() == (old / file).read_bytes()
    combined = (new / "sample_features.tsv").read_text().splitlines()
    assert combined[0].startswith("sample_id\timport.marker.measurement\tqc.sample_features.")
    assert combined[1].startswith("sB\t0.0000\t")
    assert combined[2].startswith("sA\tNA\t")
    record = json.loads((new / "sample_features.status.json").read_text())
    assert record["table_sha256"] == file_sha256(new / "sample_features.tsv")
    assert {row["name"]: row["origin"] for row in record["sources"]} == {
        name: spec.origin for name, spec in products.items()
    }


@pytest.mark.skipif(not SNAKEMAKE, reason="Snakemake unavailable")
def test_normal_dag_routes_qc_through_declared_sample_product(tmp_path):
    result, _ = run_dag(tmp_path, {"qc": {"enabled": True}, "sample_summary": {"enabled": True}})
    assert result.returncode == 0, result.stdout + result.stderr
    assert "rule publish_qc_sample_features" in result.stdout
    assert "rule all" in result.stdout
    summary_job = result.stdout.split("rule sample_summary_tables:", 1)[1].split("\n\n", 1)[0]
    assert "qc/products/sample_features.tsv" in summary_job
    assert "qc/products/sample_features.status.json" in summary_job
    assert "fastp.json" not in summary_job
    assert "sample_summary/qc.tsv" in summary_job
    assert "sample_summary/status.json" in summary_job
    assert "sample_summary/sample_features.tsv" in summary_job


def test_catalog_view_uses_typed_clusters_with_legacy_values(tmp_path):
    fasta = write(tmp_path / "catalog.fna", ">v1\nACGT\n>v2\nAC\n")
    results = tmp_path / "results"
    legacy = results / "viral_catalog"
    write(legacy / "clusters.tsv", "v1\tv1,x\nv2\tv2\n")
    receipt = legacy / "status.json"
    write_status(receipt, "completed", origin="this_run")
    typed_clusters = write(tmp_path / "clusters.tsv", "votu\tmember_count\nv1\t2\nv2\t1\n")
    builder = load_hooks(SUMMARY / "scripts/build.py")
    assert builder.catalog_row(fasta, results) == builder.catalog_row(
        fasta, results, {"clusters": str(typed_clusters), "status": str(receipt)}
    )
    typed_clusters.write_text("votu\tmember_count\nv1\t2\nforeign\t1\n")
    with pytest.raises(ValueError, match="do not match the representative catalog"):
        builder.catalog_row(fasta, results, {"clusters": str(typed_clusters), "status": str(receipt)})
