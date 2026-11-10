"""Small independently calculable contracts, without external bioinformatics tools."""

import csv
import importlib.util
import json
from pathlib import Path
import sys
from types import SimpleNamespace

import pytest

ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = ROOT / "workflow/scripts"
sys.path.insert(0, str(SCRIPTS / "catalogs"))
sys.path.insert(0, str(SCRIPTS / "annotation"))


def module(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    result = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(result)
    return result


merge = module("merge_candidates", SCRIPTS / "catalogs/merge_candidates.py")
quality = module("quality_policy", SCRIPTS / "catalogs/checkv_policy.py")
collection = module("catalog_collection", SCRIPTS / "catalogs/build_catalog.py")
summary = module("annotation_summary", SCRIPTS / "annotation/summarize.py")
context = module("dramv_context_test", SCRIPTS / "annotation/dramv_context.py")
coverm = module("coverm_test", SCRIPTS / "abundance/aggregate_coverm.py")


def test_selected_caller_union_preserves_all_sources(tmp_path):
    one = tmp_path / "a.fa"
    two = tmp_path / "b.fa"
    one.write_text(">a\nACGT\n>b\nAAAA\n")
    two.write_text(">c description\nacgt\n")
    union = merge.merge([("VIBRANT", one, None), ("VirSorter2", two, None)])
    assert len(union) == 2
    first = next(iter(union.values()))
    assert first["tools"] == ["VIBRANT", "VirSorter2"]
    assert first["ids"] == ["VIBRANT:a", "VirSorter2:c"]
    assert len(merge.merge([("VirSorter2", two, None)])) == 1


def test_dvf_filters_exact_thresholds(tmp_path):
    path = tmp_path / "prediction.tsv"
    path.write_text(
        "name\tlen\tscore\tpvalue\na\t2000\t0.7\t0.05\nb\t1999\t0.99\t0.001\nc\t3000\t0.69\t0.01\n"
    )
    assert merge.selected_dvf(path, 2000, 0.7, 0.05) == {"a"}


def test_checkv_uses_trimmed_provirus_and_rejects_wrong_coordinates(tmp_path):
    (tmp_path / "viruses.fna").write_text("")
    (tmp_path / "proviruses.fna").write_text(">parent_1 3-6/10\nACGT\n")
    q = {"parent": {"provirus": "Yes"}}
    sources = {"parent": "VirSorter2"}
    records = quality.checkv_records(tmp_path, q, sources)
    assert records[0]["sequence"] == "ACGT" and records[0]["parent_id"] == "parent"
    (tmp_path / "proviruses.fna").write_text(">parent_1 3-8/10\nACGT\n")
    with pytest.raises(ValueError, match="coordinate/length"):
        quality.checkv_records(tmp_path, q, sources)


def test_catalog_identity_keeps_source_members(tmp_path):
    a = tmp_path / "a.fa"
    b = tmp_path / "b.fa"
    a.write_text(">same\nACGT\n")
    b.write_text(">same\nAAAA\n")
    records = collection.collect({"b": b, "a": a})
    assert [r["sample_id"] for r in records] == ["a", "b"]
    assert len({r["joint_id"] for r in records}) == 2
    assert records[0]["original_id"] == records[1]["original_id"] == "same"
    assert records[0]["sequence_sha256"] != records[1]["sequence_sha256"]


def test_annotation_summary_does_not_require_unselected_tools(tmp_path):
    out = tmp_path / "imgvr"
    out.mkdir()
    (out / "status.json").write_text(json.dumps({"state": "no_hits", "records": 0}))
    (out / "evidence.tsv").write_text("entity_id\tentity_type\ttool\tevidence_json\n")
    rows, evidence = summary.summarize(tmp_path, {"imgvr"})
    assert not evidence
    assert {r["tool"]: r["state"] for r in rows} == {
        "genomad": "not_run",
        "phabox": "not_run",
        "imgvr": "no_hits",
        "eggnog": "not_run",
        "dramv": "not_run",
    }


def test_coverm_duplicate_and_nonfinite_metrics_are_errors(tmp_path):
    path = tmp_path / "profile.tsv"
    header = "Contig\tx Read Count\tx TPM\tx RPKM\tx Mean\tx Covered Fraction\n"
    path.write_text(header + "a\t1\t2\t3\t4\t0.8\na\t1\t2\t3\t4\t0.8\n")
    with pytest.raises(ValueError, match="duplicate"):
        coverm.profile(path)
    path.write_text(header + "a\t1\tnan\t3\t4\t0.8\n")
    with pytest.raises(ValueError, match="invalid"):
        coverm.profile(path)


def test_exact_context_does_not_lift_trimmed_sequence(tmp_path):
    catalog = tmp_path / "catalog.fa"
    native = tmp_path / "native.fa"
    affi = tmp_path / "affi.tab"
    catalog.write_text(">v1\nACGTACGT\n")
    native.write_text(">v1-cat_1\nACGT\n")
    # Native affi protocol has twelve pipe-separated fields, including start/end.
    affi.write_text(">v1\n" + "|".join(["gene", "1", "3"] + ["x"] * 9) + "\n")
    context.prepare(catalog, native, affi, tmp_path / "out")
    with (tmp_path / "out/id_map.tsv").open() as handle:
        row = next(csv.DictReader(handle, delimiter="\t"))
    assert row["mapping_status"] == "ordinary_annotation_only"
    assert (tmp_path / "out/exact_context_subset.fa").read_text() == ""
