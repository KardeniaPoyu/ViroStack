"""Saved-report fixture coverage for the separated descriptive host tables."""

import json
from pathlib import Path
import runpy
import shutil
import sys

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "workflow/scripts"))
from lib.content_hash import file_sha256  # noqa: E402
from lib.tables import read_tsv  # noqa: E402
from summary.source_branches import summarize_host as old_summary  # noqa: E402

MODULE = ROOT / "modules/host_summary/scripts/summarize.py"
NAMES = ("host_coupling.tsv", "host_coupling_aggregates.tsv")


def test_compatibility_api_reproduces_both_existing_files(tmp_path):
    annotation = [
        {
            "votu": " a ",
            "iphop_host_lineage": "saved-one",
            "iphop_confidence_score": "91.50",
            "iphop_methods": "reported",
            "phabox_host": "saved-one",
            "phabox_host_score": "97.00",
            "phabox_host_method": "reported",
            "imgvr_host": "saved-elsewhere",
            "imgvr_host_method": "reported",
            "crispropendb_host": "saved-rank-label",
            "crispropendb_host_rank": "family_or_order",
            "crispropendb_native_level": "4",
        },
        {"votu": "b", "iphop_host_lineage": "saved-one", "phabox_host": "Unclassified"},
        {"votu": "c", "iphop_host_lineage": "saved-one"},
        {"votu": "d"},
    ]
    abundance = [
        {"sample_id": "S2", "votu": "a", "tpm": "0"},
        {"sample": "S1", "votu": "a", "tpm": "4.0000002"},
        {"sample_id": "S2", "votu": "b", "tpm": "3.5"},
        {"sample_id": "S1", "votu": "b", "tpm": "0"},
    ]
    old_summary(annotation, abundance, tmp_path / "old")
    runpy.run_path(str(MODULE))["summarize_host"](annotation, abundance, tmp_path / "module")
    for name in NAMES:
        assert (tmp_path / "module" / name).read_bytes() == (tmp_path / "old" / name).read_bytes()


def bundle(root):
    root.mkdir(parents=True, exist_ok=True)
    files = {}
    for role in ("counts", "tpm", "rpkm", "mean_depth"):
        path = root / f"{role}.tsv"
        path.write_text("vOTU\tS2\tS1\nb\t6\t0\na\t0\t4\n")
        files[role] = str(path)
    manifest = root / "set.json"
    manifest.write_text(
        json.dumps(
            {
                "metadata": {
                    "policy": "fixture",
                    "sample_ids": ["S2", "S1"],
                    "file_sha256": {role: file_sha256(path) for role, path in files.items()},
                },
                "files": {key: Path(path).name for key, path in files.items()},
            }
        )
    )
    return {"manifest": str(manifest), **files}


def link(root, file, votu, host, source, score):
    path = root / file
    path.write_text(
        "votu\thost_id\thost_rank\tsource\tmethod\tscore\n"
        f"{votu}\t{host}\tsaved_label\t{source}\trecorded\t{score}\n"
    )
    return path


@pytest.mark.parametrize("use_manifest", [True, False])
def test_typed_summary_preserves_each_report_and_score_text(tmp_path, use_manifest):
    files = bundle(tmp_path)
    if not use_manifest:
        files.pop("manifest")
    links = [
        link(tmp_path, "first.tsv", "a", "same-label", "fixture-one", "83.50"),
        link(tmp_path, "second.tsv", "a", "same-label", "fixture-two", ""),
        link(tmp_path, "third.tsv", "b", "same-label", "fixture-one", "90"),
    ]
    original = {Path(path): file_sha256(path) for path in (*links, *files.values())}
    runpy.run_path(str(MODULE))["summarize_products"](links, files, tmp_path / "projected")
    assert {path: file_sha256(path) for path in original} == original
    _, rows = read_tsv(tmp_path / "projected/host_coupling.tsv")
    assert [(row["source"], row["votu"], row["score"], row["max_tpm"]) for row in rows] == [
        ("fixture-one", "b", "90", "6"),
        ("fixture-one", "a", "83.50", "4"),
        ("fixture-two", "a", "", "4"),
    ]
    _, grouped = read_tsv(tmp_path / "projected/host_coupling_aggregates.tsv")
    assert [(row["source"], row["votu_count"], row["positive_sample_count"]) for row in grouped] == [
        ("fixture-one", "2", "2"),
        ("fixture-two", "1", "1"),
    ]


def test_report_cannot_name_an_identifier_outside_its_abundance_axis(tmp_path):
    files = bundle(tmp_path)
    unknown = link(tmp_path, "unknown.tsv", "missing", "saved-label", "fixture", "")
    with pytest.raises(ValueError, match="missing foreign key"):
        runpy.run_path(str(MODULE))["summarize_products"]([unknown], files, tmp_path / "projected")
    assert not (tmp_path / "projected").exists()


@pytest.mark.skipif(not shutil.which("snakemake"), reason="Snakemake unavailable")
def test_project_plan_reads_only_saved_products(tmp_path):
    planner = runpy.run_path(str(ROOT / "scripts/plan_fingerprint.py"))
    config = planner["make_project"](tmp_path, {"host_summary": {"enabled": True}})
    files = bundle(tmp_path / "saved")
    links = link(tmp_path, "links.tsv", "a", "saved-label", "fixture", "")
    effective = yaml.safe_load(config.read_text())
    effective["inputs"]["products"] = {
        "stored_abundance": {"type": "abundance_set@1", "files": files},
        "stored_links": {"type": "host_links@1", "files": {"table": str(links)}},
    }
    config.write_text(yaml.safe_dump(effective))
    plan = planner["dry_run"](config, tmp_path)
    assert plan.returncode == 0, plan.stdout + plan.stderr
    jobs = planner["parse_jobs"](plan.stdout, lambda value: value)
    assert {job["rule"] for job in jobs} == {"all", "summarize_reported_hosts"}
    job = next(job for job in jobs if job["rule"] == "summarize_reported_hosts")
    assert set(job["input"]) == {str(links), *files.values()}
    assert {Path(path).name for path in job["output"]} == set(NAMES)


def axis_bundle(root, axis=("v1", "v2")):
    root.mkdir(parents=True, exist_ok=True)
    files = {}
    for role in ("counts", "tpm", "rpkm", "mean_depth"):
        path = root / f"{role}.tsv"
        path.write_text("vOTU\tS1\n" + "".join(f"{votu}\t{index + 1}\n" for index, votu in enumerate(axis)))
        files[role] = str(path)
    return files


def test_host_summary_keeps_phabox_host_rows_from_a_feature_product(tmp_path):
    """PhaBOX publishes no host_links@1; its host columns still reach the report as `phabox2` rows."""
    catalog = tmp_path / "catalog.fna"
    catalog.write_text(">v1\nACGT\n>v2\nAAAA\n")
    table = tmp_path / "phabox.tsv"
    table.write_text("votu\thost\thost_score\thost_method\nv1\tHostA\t80\tCHERRY\n")
    status = tmp_path / "phabox.json"
    status.write_text(
        json.dumps(
            {
                "output_schema_version": 1,
                "state": "completed",
                "catalog_sha256": file_sha256(catalog),
                "table_sha256": file_sha256(table),
            }
        )
    )
    features = {
        "phabox.phabox": {
            "type": "votu_features@1",
            "table": str(table),
            "status": str(status),
            "fields": {
                "host": {"type": "string", "unit": "label", "compatibility_name": "phabox_host"},
                "host_score": {
                    "type": "string",
                    "unit": "source_value",
                    "compatibility_name": "phabox_host_score",
                },
                "host_method": {
                    "type": "string",
                    "unit": "label",
                    "compatibility_name": "phabox_host_method",
                },
            },
        }
    }
    links = tmp_path / "links.tsv"
    links.write_text(
        "votu\thost_id\thost_rank\tsource\tmethod\tscore\nv1\tg__X\tgenus\tiphop:default\tblast\t90\n"
    )
    api = runpy.run_path(str(MODULE))
    api["summarize_products"](
        [links], axis_bundle(tmp_path / "set"), tmp_path / "out", features=features, catalog=catalog
    )
    _, rows = read_tsv(tmp_path / "out/host_coupling.tsv")
    assert [(row["source"], row["host"], row["votu"], row["score"], row["method"]) for row in rows] == [
        ("iphop:default", "g__X", "v1", "90", "blast"),
        ("phabox2", "HostA", "v1", "80", "CHERRY"),
    ]
