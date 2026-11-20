"""Byte parity for the saved observations consumed by the sample merger."""

import csv
import hashlib
import json
import os
import runpy
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
SOURCE = Path(os.environ.get("VIROSTACK_SOURCE_CHECKOUT", ROOT)).resolve()
sys.path[:0] = [str(ROOT / "modules/sample_summary/scripts"), str(SOURCE / "workflow/scripts")]
from lib.contracts import schema_registry, validate_product  # noqa: E402
from merge_sample_features import merge_sample_features  # noqa: E402

SAMPLES = ["S2", "S1"]


def text(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(data)
    return path


def record(path, value):
    return text(path, json.dumps(value) + "\n")


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def table(path):
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        return reader.fieldnames, list(reader)


def feature(root, fields, rows, *, origin="this_run", kind="string"):
    root.mkdir(parents=True, exist_ok=True)
    data = root / "table.tsv"
    with data.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=["sample_id", *fields], delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)
    receipt = record(
        root / "status.json",
        {
            "output_schema_version": 1,
            "origin": "this_run",
            "state": "completed",
            "sample_ids": SAMPLES,
            "table_sha256": sha256(data),
            "columns": [
                {"name": key, "type": kind, "unit": "fixture", "nullable": kind == "string"} for key in fields
            ],
        },
    )
    return {
        "type": "sample_features@1",
        "origin": origin,
        "files": {"table": str(data), "status": str(receipt)},
    }


def legacy_sample_summary(tmp_path):
    api = runpy.run_path(str(SOURCE / "workflow/scripts/sample_summary/build.py"))
    original = tmp_path / "legacy"
    inputs = tmp_path / "inputs"
    contigs = {}
    for sample in SAMPLES:
        before, after = (0, 0) if sample == "S1" else (10, 8)
        record(
            inputs / f"qc/{sample}/fastp.json",
            {
                "summary": {
                    "before_filtering": {"total_reads": before},
                    "after_filtering": {
                        "total_reads": after,
                        "q20_rate": 0.9,
                        "q30_rate": 0.8,
                        "gc_content": 0.4,
                    },
                }
            },
        )
        contigs[sample] = str(
            text(tmp_path / f"{sample}_contigs.fna", ">c1\nAAAAA\n>c2\nAAA\n" if before else "")
        )
        source_rows = "c1\tOne,Two\nc2\tTwo\n" if before else ""
        text(inputs / f"viral_detection/{sample}/sources.tsv", "candidate_id\tsource_tools\n" + source_rows)
        quality_rows = "c1\tcomplete\nc2\t\n" if before else ""
        text(inputs / f"viral_quality/{sample}/decisions.tsv", "contig_id\tcheckv_quality\n" + quality_rows)
        for producer in ("qc", "assembly", "viral_detection", "viral_quality"):
            record(
                inputs / f"{producer}/{sample}/status.json",
                {
                    "state": "succeeded" if before or producer == "qc" else "no_candidates",
                    "tools": ["One", "Two"],
                },
            )
    catalog = text(tmp_path / "catalog.fna", ">r1\nAAAAAAAAAA\n>r2\nAAAAAAAAAAAAA\n")
    text(inputs / "viral_catalog/clusters.tsv", "r1\tr1,c2\nr2\tr2\n")
    record(inputs / "viral_catalog/status.json", {"state": "succeeded"})

    api["main"](
        [
            "--samples",
            json.dumps(SAMPLES),
            "--results",
            str(inputs),
            "--output",
            str(original),
            "--tables",
            *api["TABLES"],
            "--skipped",
            "{}",
            "--contigs",
            json.dumps(contigs),
            "--assembly-origin",
            "produced",
            "--catalog",
            str(catalog),
        ]
    )
    return original


def declare_saved_view(root, product_name, path):
    columns, rows = table(path)
    fields = [column for column in columns if column != "sample"]
    by_sample = {sample: [row for row in rows if row["sample"] == sample] for sample in SAMPLES}
    projections, declaration = [], []
    for index in range(len(by_sample[SAMPLES[0]])):
        row_fields = {column: f"row_{index}_{position}" for position, column in enumerate(fields)}
        projections.append(
            {
                "fields": {
                    "sample": "sample_id",
                    **{column: f"{product_name}.{field}" for column, field in row_fields.items()},
                }
            }
        )
        declaration.extend(row_fields.values())
    products = []
    for sample in reversed(SAMPLES):
        cells = {"sample_id": sample}
        for index, row in enumerate(by_sample[sample]):
            cells.update({f"row_{index}_{position}": row[column] for position, column in enumerate(fields)})
        products.append(cells)
    return feature(root, declaration, products), {"columns": columns, "rows": projections}


def test_legacy_reports_match_existing_producer_bytes(tmp_path):
    original = legacy_sample_summary(tmp_path)
    products, views = {}, {}
    for index, name in enumerate(("qc", "assembly", "candidate_support", "viral_quality")):
        product = f"observation.group_{index}"
        products[product], views[name] = declare_saved_view(
            tmp_path / product, product, original / f"{name}.tsv"
        )
    catalog = original / "catalog.tsv"
    merged = tmp_path / "merged"
    merge_sample_features(
        SAMPLES,
        products,
        merged,
        schema_dir=SOURCE / "schemas",
        legacy={
            "views": views,
            "passthrough": {"catalog": {"path": str(catalog), "sha256": sha256(catalog)}},
        },
    )
    for expected in original.iterdir():
        assert expected.read_bytes() == (merged / expected.name).read_bytes(), expected.name
    receipt = json.loads((merged / "sample_features.status.json").read_text())
    schema = schema_registry(SOURCE / "schemas")["sample_features@1"]
    table_path = merged / "sample_features.tsv"
    typed = validate_product(table_path, schema, columns=receipt["columns"])[""]
    assert [row["sample_id"] for row in typed] == SAMPLES
    assert receipt["table_sha256"] == sha256(table_path)


def test_sparse_features_leave_absent_values_missing_and_preserve_real_zero(tmp_path):
    product = feature(tmp_path / "source", ["reads"], [{"sample_id": "S2", "reads": "0"}], kind="integer")
    output = tmp_path / "output"
    merge_sample_features(SAMPLES, {"fixture.counts": product}, output, schema_dir=SOURCE / "schemas")
    assert (
        output / "sample_features.tsv"
    ).read_bytes() == b"sample_id\tfixture.counts.reads\nS2\t0\nS1\tNA\n"
    receipt = json.loads((output / "sample_features.status.json").read_text())
    assert receipt["columns"][0]["nullable"] is True
    legacy = {
        "views": {
            "report": {
                "columns": ["sample", "reads"],
                "rows": [{"fields": {"sample": "sample_id", "reads": "fixture.counts.reads"}}],
            }
        }
    }
    other = tmp_path / "views"
    with pytest.raises(ValueError, match="Incomplete legacy row projection for sample S1"):
        merge_sample_features(
            SAMPLES, {"fixture.counts": product}, other, schema_dir=SOURCE / "schemas", legacy=legacy
        )
    assert not (other / "status.json").exists() and not (other / "report.tsv").exists()


@pytest.mark.parametrize("fault", ["checksum", "sample_axis"])
def test_invalid_input_is_rejected_before_publication(tmp_path, fault):
    product = feature(tmp_path / "source", ["value"], [{"sample_id": "S2", "value": "present"}])
    if fault == "checksum":
        Path(product["files"]["table"]).write_text("sample_id\tvalue\nS2\tdifferent\n")
        message = "table digest differs"
    else:
        status = Path(product["files"]["status"])
        current = json.loads(status.read_text())
        current["sample_ids"] = list(reversed(SAMPLES))
        record(status, current)
        message = "sample axis differs"
    output = tmp_path / "output"
    with pytest.raises(ValueError, match=message):
        merge_sample_features(SAMPLES, {"fixture.labels": product}, output, schema_dir=SOURCE / "schemas")
    assert not output.exists()
