"""Retain observed legacy columns from inert saved representative records."""

import json
import os
import runpy
import subprocess
import sys
from pathlib import Path

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[3]
sys.path[:0] = [str(ROOT / "workflow/scripts"), str(ROOT / "modules/result_summary/scripts")]
from compatibility_history import build_history  # noqa: E402
from compatibility_view import write_annotation  # noqa: E402
from lib.feature_products import declared_products  # noqa: E402
from lib.retained_projection import retain_projection, retained_feature_fields  # noqa: E402
from lib.tables import read_tsv  # noqa: E402
from merge_features import merge_features  # noqa: E402


def text(path, value):
    path.write_text(value)
    return path


def test_saved_projection_retains_legacy_cells_order_and_header(tmp_path):
    name = "catalog_quality.quality"
    module = yaml.safe_load((ROOT / "modules/catalog_quality/module.yaml").read_text())
    fields = declared_products(module)["quality"]["fields"]
    publisher = runpy.run_path(str(ROOT / "modules/catalog_quality/scripts/products.py"))["project"]
    catalog = text(tmp_path / "catalog.fna", ">v2\nACGTACGT\n>v1\nACGT\n")
    headers = [
        "contig_id",
        "custom-note",
        "completeness",
        "checkv_custom-note",
        "checkv_quality",
        "ScoreCase",
        "contig_length",
        "state",
        "QC Side",
    ]
    source = text(
        tmp_path / "quality_summary.tsv",
        "\t".join(headers) + "\nv2\tlost\t88.00\tNA\treview\t0.00\t008\tbad\t\n"
        "v1\tloser\t99.0\t\taccepted\t0\t004\tbad\tNA\n",
    )
    raw = source.read_bytes()
    source_status = text(tmp_path / "native-status.json", '{"state":"succeeded"}\n')
    table_path, status_path = tmp_path / "typed.tsv", tmp_path / "typed.json"
    publisher(catalog, source, source_status, table_path, status_path, fixed_fields=fields)
    assert source.read_bytes() == raw

    receipt = json.loads(status_path.read_text())
    assert receipt["retained_source_columns"] == headers
    bindings = {row["source_column"]: row for row in receipt["retained_column_bindings"]}
    assert bindings["custom-note"]["field"] == bindings["checkv_custom-note"]["field"]
    assert bindings["state"] == {
        "source_column": "state",
        "field": None,
        "compatibility_name": "checkv_state",
    }
    combined = retained_feature_fields(fields, receipt)
    observed_names = [combined[field]["compatibility_name"] for field in receipt["observed_fields"]["v1"]]
    assert observed_names == [
        "checkv_custom-note",
        "checkv_completeness",
        "checkv_quality",
        "checkv_ScoreCase",
        "checkv_contig_length",
        "checkv_QC Side",
    ]
    assert "checkv_viral_genes" not in observed_names

    specs = {
        name: {
            "type": "votu_features@1",
            "table": str(table_path),
            "status": str(status_path),
            "fields": fields,
        }
    }
    merged = tmp_path / "merged"
    provenance = merge_features(catalog, specs, merged)
    _, rows = read_tsv(merged / "features.tsv", ["votu"])
    _, columns = read_tsv(merged / "features.columns.tsv", ["column"])
    history = build_history(
        rows, columns, specs, provenance, emitter_order=[name], source_roles={name: "checkv"}
    )
    assert history["extras"] == [
        "checkv_custom-note",
        "checkv_ScoreCase",
        "checkv_contig_length",
        "checkv_QC Side",
    ]
    history["aliases"]["catalog.length"] = "length"
    columns.append({"column": "catalog.length"})
    for row in rows:
        row["catalog.length"] = {"v1": "4", "v2": "8"}[row["votu"]]
    output = merged / "annotation.tsv"
    write_annotation(output, rows, columns, **history)
    header, table_rows = read_tsv(output, ["votu"])
    assert header[-4:] == history["extras"]
    assert table_rows[0]["checkv_custom-note"] == "" and table_rows[1]["checkv_custom-note"] == "NA"
    assert table_rows[0]["checkv_QC Side"] == "NA" and table_rows[1]["checkv_QC Side"] == ""
    assert [row["checkv_ScoreCase"] for row in table_rows] == ["0", "0.00"]
    assert [row["checkv_completeness"] for row in table_rows] == ["99.0", "88.00"]
    assert [row["checkv_contig_length"] for row in table_rows] == ["004", "008"]
    assert [row["checkv_state"] for row in table_rows] == ["completed", "completed"]

    if frozen := os.environ.get("VIROSTACK_GOLD_CHECKOUT"):
        baseline = tmp_path / "baseline"
        old = subprocess.run(
            [
                sys.executable,
                "-B",
                str(Path(frozen) / "workflow/scripts/summary/build.py"),
                "--catalog",
                str(catalog),
                "--sources",
                json.dumps({"checkv": str(source)}),
                "--statuses",
                json.dumps({"checkv": str(source_status)}),
                "--metadata",
                "",
                "--out",
                str(baseline),
            ],
            capture_output=True,
            text=True,
            timeout=120,
        )
        assert old.returncode == 0, old.stderr
        assert output.read_bytes() == (baseline / "annotation.tsv").read_bytes()


@pytest.mark.parametrize(
    "case, message",
    [
        ("duplicate_header", "duplicate column names"),
        ("duplicate_id", "duplicate representative ID"),
        ("replace_declaration", "distinct additions"),
    ],
)
def test_rejects_ambiguous_source_metadata_and_receipt_mutation(tmp_path, case, message):
    fixed = {"number": {"type": "number", "unit": "arbitrary", "compatibility_name": "legacy_number"}}
    data = "identifier\tnumber\nfixture\t1\n"
    if case == "duplicate_header":
        data = "identifier\tnumber\tnumber\nfixture\t1\t2\n"
    elif case == "duplicate_id":
        data += "fixture\t3\n"
    source = text(tmp_path / "saved.tsv", data)
    with pytest.raises(ValueError, match=message):
        if case == "replace_declaration":
            retained_feature_fields(fixed, {"retained_feature_columns": {"number": {"type": "string"}}})
        else:
            retain_projection(source, fixed, id_column="identifier", prefix="legacy_")
