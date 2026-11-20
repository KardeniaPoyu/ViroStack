"""Typed projections retain byte identity, order, and missing values."""

import json
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow/scripts"))
from lib.content_hash import file_sha256  # noqa: E402
from lib.feature_products import load_features  # noqa: E402
from lib.publish_products import publish_features  # noqa: E402

FIELDS = {"span": {"type": "integer", "unit": "bp"}, "signal": {"type": "number", "unit": "fraction"}}


def outputs(tmp_path, contents):
    catalog = tmp_path / "catalog.fna"
    catalog.write_text(contents)
    return catalog, tmp_path / "features.tsv", tmp_path / "status.json"


def test_publisher_stays_bound_to_catalog_table_and_column_order(tmp_path):
    catalog, table, status = outputs(tmp_path, ">second\nACGT\n>first\nAAAA\n")
    records = {"first": {"signal": 0}, "second": {"span": 4}}
    publish_features(catalog, table, status, FIELDS, records, "completed")
    assert table.read_bytes() == b"votu\tspan\tsignal\nsecond\t4\t\nfirst\t\t0\n"
    receipt = json.loads(status.read_text())
    assert receipt["catalog_sha256"] == file_sha256(catalog)
    assert receipt["table_sha256"] == file_sha256(table)
    assert receipt["origin"] == "this_run"
    record = {
        "example.projection": {
            "type": "votu_features@1",
            "table": str(table),
            "status": str(status),
            "fields": FIELDS,
        }
    }
    rows, _, _ = load_features(record, catalog, {"second", "first"}, results=tmp_path)
    assert rows["first"]["example__projection__signal"] == "0"
    assert rows["first"]["example__projection__span"] == ""


def test_failed_projection_never_publishes_an_incomplete_table(tmp_path):
    catalog, table, status = outputs(tmp_path, ">v1\nACGT\n")
    with pytest.raises(ValueError, match="invalid span"):
        publish_features(catalog, table, status, FIELDS, {"v1": {"span": "wrong"}}, "completed")
    assert not table.exists() and not status.exists()


def test_empty_catalog_produces_a_header_and_bound_state(tmp_path):
    catalog, table, status = outputs(tmp_path, "")
    publish_features(catalog, table, status, FIELDS, {}, "empty_candidates")
    assert table.read_text() == "votu\tspan\tsignal\n"
    assert json.loads(status.read_text())["state"] == "empty_candidates"


def test_features_can_retain_a_distinct_producer_state(tmp_path):
    catalog, table, status = outputs(tmp_path, ">v1\nACGT\n")
    publish_features(catalog, table, status, FIELDS, {}, "no_hits", source_state="empty_candidates")
    metadata = json.loads(status.read_text())
    assert metadata["state"] == "no_hits"
    assert metadata["source_state"] == "empty_candidates"
