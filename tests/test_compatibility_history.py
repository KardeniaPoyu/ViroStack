"""Reconstruct historical header order from sparse, producer-recorded observations."""

import csv
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from modules.result_summary.scripts.compatibility_history import build_history  # noqa: E402
from modules.result_summary.scripts.compatibility_view import write_annotation  # noqa: E402


def product(**aliases):
    return {
        "fields": {
            field: {"type": "string", "unit": "source_value", "compatibility_name": alias}
            for field, alias in aliases.items()
        }
    }


def test_sparse_history_uses_catalog_then_emitter_then_observed_order(tmp_path):
    products = {
        "computed.egg": product(label="eggnog_preferred_names"),
        "computed.dram": product(count="dramv_gene_count", ko="dramv_ko_ids", ranks="dramv_rank_summary"),
        "demo.composition": {
            "fields": {field: {"type": "string", "unit": "records"} for field in ("a", "b")}
        },
    }
    columns = [{"column": f"{name}.{key}"} for name, spec in products.items() for key in spec["fields"]]
    rows = [
        {"votu": "v2", "length": "4", "computed.dram.ranks": "High:1"},
        {
            "votu": "v1",
            "length": "8",
            "computed.dram.ko": "ToyValue",
            "computed.egg.label": "ToyLabel",
            "demo.composition.a": "0.80",
        },
    ]
    receipts = [
        {
            "source": "computed.egg",
            "state": "completed",
            "source_state": "provided",
            "observed_fields": {"v1": ["label"]},
        },
        {"source": "demo.composition", "state": "completed"},
        {
            "source": "computed.dram",
            "state": "completed",
            "source_state": "no_hits",
            "observed_fields": {"v1": ["ko", "count"], "v2": ["ranks"]},
        },
    ]
    history = build_history(
        rows,
        columns,
        products,
        receipts,
        emitter_order=["computed.dram", "computed.egg"],
        source_roles={"computed.egg": "eggnog", "computed.dram": "dramv"},
        passthrough={
            "demo.composition.b": "demo__composition__b",
            "demo.composition.a": "demo__composition__a",
        },
    )
    assert history["states"] == {"eggnog": "completed", "dramv": "no_hits"}
    assert history["extras"] == [
        "dramv_ko_ids",
        "dramv_gene_count",
        "eggnog_preferred_names",
        "dramv_rank_summary",
    ]
    output = tmp_path / "annotation.tsv"
    write_annotation(output, rows, columns, **history)
    with output.open(newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        headers = reader.fieldnames
        first, second = reader
    assert headers[-6:] == ["demo__composition__b", "demo__composition__a", *history["extras"]]
    assert first["votu"] == "v1" and second["votu"] == "v2"
    # A column can be historically present with an explicitly blank value.
    assert first["dramv_gene_count"] == ""
    assert first["dramv_state"] == "no_hits" and first["eggnog_state"] == "completed"
    assert first["demo__composition__a"] == "0.80"


@pytest.mark.parametrize(
    ("recorded", "diagnostic"),
    [
        (None, "missing or invalid sparse field history"),
        ({}, "completed features require sparse field history"),
        ({"v1": []}, "missing sparse history"),
        ({"v1": ["unknown"]}, "invalid observed fields"),
    ],
)
def test_dynamic_columns_reject_incomplete_or_inconsistent_evidence(recorded, diagnostic):
    name = "computed.dram"
    receipt = {"source": name, "state": "completed"}
    if recorded is not None:
        receipt["observed_fields"] = recorded
    with pytest.raises(ValueError, match=diagnostic):
        build_history(
            [{"votu": "v1", "computed.dram.ko": "ToyValue"}],
            [{"column": "computed.dram.ko"}],
            {name: product(ko="dramv_ko_ids")},
            [receipt],
            emitter_order=[name],
        )


def test_unobserved_columns_do_not_become_headers_and_legacy_state_is_preserved():
    name = "computed.egg"
    rows = [{"votu": "v1", "computed.egg.label": ""}]
    sources = [
        {"source": name, "state": "no_hits", "source_state": "empty_candidates", "observed_fields": {}}
    ]
    history = build_history(
        rows,
        [{"column": "computed.egg.label"}],
        {name: product(label="eggnog_preferred_names")},
        sources,
        emitter_order=[name],
        source_roles={name: "eggnog"},
        states={"checkv": "unavailable"},
    )
    assert history["extras"] == [] and history["states"] == {
        "eggnog": "empty_candidates",
        "checkv": "unavailable",
    }


def test_duplicate_legacy_column_claims_do_not_create_a_history():
    first, second = "one.check", "two.check"
    with pytest.raises(ValueError, match="Ambiguous legacy column"):
        build_history(
            [{"votu": "v1"}],
            [{"column": f"{name}.estimate"} for name in (first, second)],
            {name: product(estimate="checkv_contamination") for name in (first, second)},
            [{"source": name, "state": "completed"} for name in (first, second)],
            emitter_order=[first, second],
        )
