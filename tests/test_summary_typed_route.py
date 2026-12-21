"""The summary reads this run's sources through their typed products (merge bar item a, 2026-12-22).

A source a producer of this run writes is read from the votu_features product the producer declares
(`legacy_summary_sources`: `typed_product`, or `typed_products` for a hook's roles); the native-table
route (`build_result_summary`) runs only when the summary imports a source, which keeps the old
calculation for one release (owner decision 3). The imported IMG/VR metadata is a reference table: it is
projected for this run's designated IMG/VR targets instead of sending the summary down the old route.
"""

import json
import runpy
import shlex
import shutil
import sys
from pathlib import Path

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow/scripts"))
needs_snakemake = pytest.mark.skipif(not shutil.which("snakemake"), reason="Snakemake unavailable")
NATIVE = (
    "viral_annotation/genomad/taxonomy.tsv",
    "viral_annotation/phabox/native.tsv",
    "viral_annotation/imgvr/native.tsv",
    "viral_annotation/eggnog/native.tsv",
    "host_prediction/prediction/predictions.json",
    "catalog_quality/quality_summary.tsv",
    "contamination_flags/votu_flags.tsv",
)


def plan(tmp_path, change=None):
    api = runpy.run_path(str(ROOT / "scripts/plan_fingerprint.py"))
    config = api["make_project"](tmp_path, api["scenarios"]()["recipe/reads-to-virome-ecology"])
    if change:
        settings = yaml.safe_load(config.read_text())
        change(tmp_path, settings["modules"])
        config.write_text(yaml.safe_dump(settings))
    result = api["dry_run"](config, tmp_path)
    assert result.returncode == 0, result.stdout + result.stderr
    return result.stdout


def job(output, rule):
    return output.split(f"rule {rule}:", 1)[1].split("\n\n", 1)[0]


def option(block, name):
    words = shlex.split(
        next(line for line in block.splitlines() if "Shell command:" in line).split(":", 1)[1]
    )
    return words[words.index(name) + 1]


@needs_snakemake
def test_this_run_sources_are_read_through_their_typed_products(tmp_path):
    output = plan(tmp_path)
    assert "rule build_result_summary:" not in output
    summary = job(output, "publish_typed_summary")
    inputs = next(line for line in summary.splitlines() if line.strip().startswith("input:"))
    for table in NATIVE:
        assert f"results/{table}" not in inputs, table
    for product in (
        "viral_annotation/genomad/features.tsv",
        "host_prediction/products",
        "taxonomy_consensus",
    ):
        assert product in inputs, product
    history = json.loads(option(summary, "--history-json"))
    # sources.tsv keeps the native tables the products were made from.
    assert history["native_source_paths"]["genomad"].endswith("results/viral_annotation/genomad/taxonomy.tsv")
    assert history["native_source_paths"]["iphop"].endswith("prediction/predictions.json")
    order = history["emitter_order"]
    assert order.index("viral_annotation.genomad") < order.index("host_prediction.features")
    assert order.index("catalog_quality.quality") < order.index("taxonomy_consensus.taxonomy")
    assert order[-1] == "contamination_flags.flags"


@needs_snakemake
def test_an_imported_source_keeps_the_old_calculation(tmp_path):
    def import_genomad(root, modules):
        (root / "saved").mkdir()
        (root / "saved/genomad.tsv").write_text("seq_name\tlineage\n")
        modules["result_summary"].setdefault("parameters", {}).setdefault("imports", {})["genomad"] = (
            "saved/genomad.tsv"
        )

    output = plan(tmp_path, import_genomad)
    assert "rule publish_typed_summary:" not in output
    assert "saved/genomad.tsv" in job(output, "build_result_summary")


@needs_snakemake
def test_the_imgvr_reference_table_is_projected_without_the_old_route(tmp_path):
    def metadata(root, modules):
        (root / "reference").mkdir()
        (root / "reference/imgvr.tsv").write_text("UVIG\tTaxonomic classification\n")
        modules["result_summary"].setdefault("parameters", {}).setdefault("imports", {})["imgvr_metadata"] = (
            "reference/imgvr.tsv"
        )

    output = plan(tmp_path, metadata)
    assert "rule build_result_summary:" not in output
    projection = job(output, "project_summary_imgvr_metadata")
    assert "reference/imgvr.tsv" in projection and "viral_annotation/imgvr/features.tsv" in projection
    history = json.loads(option(job(output, "publish_typed_summary"), "--history-json"))
    assert history["imported_source_paths"]["imgvr_metadata"].endswith("reference/imgvr.tsv")
    assert "result_summary.imgvr_metadata" in history["emitter_order"]


def test_imgvr_metadata_product_has_the_cells_of_the_old_view(tmp_path):
    from lib.tables import read_tsv

    catalog = tmp_path / "catalog.fna"
    catalog.write_text(">v1\nACGT\n>v2\nACGT\n>v3\nACGT\n")
    table = tmp_path / "imgvr.tsv"
    table.write_text("votu\tuvig\tsubject\nv1\tu1\tu1|x\nv2\tu9\tu9|x\n")
    status = tmp_path / "imgvr.status.json"
    status.write_text('{"state": "completed"}\n')
    metadata = tmp_path / "metadata.tsv"
    metadata.write_text(
        "UVIG\tTaxonomic classification\tHost taxonomy prediction\tHost prediction method\n"
        "u1\tr__Riboviria\tg__Escherichia\tCRISPR\n"
    )
    out = tmp_path / "out"
    script = runpy.run_path(str(ROOT / "modules/result_summary/scripts/imgvr_metadata_product.py"))
    script["main"](
        [
            *("--catalog", str(catalog), "--imgvr-table", str(table), "--imgvr-status", str(status)),
            *("--metadata", str(metadata), "--table", str(out / "t.tsv"), "--status", str(out / "s.json")),
        ]
    )
    _, rows = read_tsv(out / "t.tsv", ["votu"])
    # The earlier view wrote the three cells for every vOTU with a designated target, blank when the
    # metadata has no row for it, and nothing for a vOTU without a target.
    assert rows == [
        {"votu": "v1", "lineage": "r__Riboviria", "host": "g__Escherichia", "host_method": "CRISPR"},
        {"votu": "v2", "lineage": "", "host": "", "host_method": ""},
    ]
    receipt = json.loads((out / "s.json").read_text())
    assert receipt["state"] == "completed"
    assert receipt["observed_fields"]["v1"] == ["lineage", "host", "host_method"]


def test_a_table_its_producer_did_not_write_keeps_the_imported_origin():
    sys.path.insert(0, str(ROOT / "modules/result_summary/scripts"))
    from assemble import summary_source_rows

    history = {
        "native_source_paths": {"dramv": "work/dramv_import/annotations.tsv", "eggnog": "eggnog/native.tsv"},
        "imported_origins": ["dramv"],
    }
    rows = {
        row["source"]: row
        for row in summary_source_rows(history, None, {"dramv": "completed", "eggnog": "completed"})
    }
    assert (rows["dramv"]["origin"], rows["eggnog"]["origin"]) == ("imported", "this_run")
    assert rows["genomad"]["state"] == "disabled"
