"""The typed assembly joins by representative ID and preserves missingness."""

import csv
import json
import subprocess
import sys
from pathlib import Path

from retained_summary_test_support import retained_input_args

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "modules/result_summary/scripts/assemble.py"


def test_summary_assembles_compatibility_view_without_tool_inputs(tmp_path):
    catalog = tmp_path / "catalog.fna"
    catalog.write_text(">b\nACGT\n>a\nAA\n")
    products, history, out = (tmp_path / name for name in ("products.json", "history.json", "output"))
    products.write_text("{}\n")
    history.write_text(json.dumps({"states": {}, "extras": []}))
    subprocess.run(
        [
            sys.executable,
            "-B",
            str(SCRIPT),
            "--catalog",
            str(catalog),
            "--products",
            str(products),
            "--history",
            str(history),
            "--outdir",
            str(out),
        ],
        check=True,
        capture_output=True,
        text=True,
    )
    with (out / "annotation.tsv").open(newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    assert [(row["votu"], row["length"]) for row in rows] == [("a", "2"), ("b", "4")]
    assert (out / "features.tsv").read_text() == "votu\na\nb\n"
    previous = tmp_path / "retained"
    subprocess.run(
        [
            sys.executable,
            "-B",
            str(ROOT / "modules/result_summary/scripts/retained_build.py"),
            "--catalog",
            str(catalog),
            *retained_input_args({}),
            "--out",
            str(previous),
        ],
        check=True,
        capture_output=True,
        text=True,
    )
    for name in (
        "annotation.tsv",
        "abundance.tsv",
        "sources.tsv",
        "status.json",
        "lifestyle_by_sample.tsv",
        "lifestyle_summary.tsv",
        "host_coupling.tsv",
        "host_coupling_aggregates.tsv",
    ):
        assert (out / name).read_bytes() == (previous / name).read_bytes()


def test_summary_reconstructs_sparse_legacy_header_from_the_merged_receipt(tmp_path):
    import hashlib

    catalog = tmp_path / "catalog.fna"
    catalog.write_text(">z\nACGT\n>a\nAA\n")
    table = tmp_path / "table.tsv"
    table.write_text("votu\tfirst\tsecond\na\tNA\t0\nz\t2\t\n")
    receipt = tmp_path / "table.status.json"
    receipt.write_text(
        json.dumps(
            {
                "output_schema_version": 1,
                "state": "completed",
                "catalog_sha256": hashlib.sha256(catalog.read_bytes()).hexdigest(),
                "table_sha256": hashlib.sha256(table.read_bytes()).hexdigest(),
                "observed_fields": {"a": ["second", "first"], "z": ["first"]},
            }
        )
    )
    products, history, out = (tmp_path / name for name in ("products.json", "history.json", "output"))
    products.write_text(
        json.dumps(
            {
                "import.saved": {
                    "type": "votu_features@1",
                    "table": str(table),
                    "status": str(receipt),
                    "fields": {
                        "first": {
                            "type": "number",
                            "unit": "records",
                            "compatibility_name": "eggnog_ko",
                        },
                        "second": {
                            "type": "number",
                            "unit": "records",
                            "compatibility_name": "dramv_ko_ids",
                        },
                    },
                }
            }
        )
    )
    history.write_text(json.dumps({"emitter_order": ["import.saved"]}))
    subprocess.run(
        [
            sys.executable,
            "-B",
            str(SCRIPT),
            "--catalog",
            str(catalog),
            "--products",
            str(products),
            "--history",
            str(history),
            "--outdir",
            str(out),
        ],
        check=True,
        capture_output=True,
        text=True,
    )
    rows = (out / "annotation.tsv").read_bytes().split(b"\r\n")
    assert rows[0].split(b"\t")[-2:] == [b"dramv_ko_ids", b"eggnog_ko"]
    assert rows[1].split(b"\t")[-2:] == [b"0", b"NA"]
    assert rows[2].split(b"\t")[-2:] == [b"", b"2"]


def test_a_column_outside_the_mapping_file_stays_out_of_the_annotation_view(tmp_path):
    """annotation.tsv takes its columns only from legacy-columns.json; others stay in features.tsv."""
    import hashlib

    catalog = tmp_path / "catalog.fna"
    catalog.write_text(">a\nACGT\n")
    table = tmp_path / "table.tsv"
    table.write_text("votu\tscore\na\t2\n")
    receipt = tmp_path / "table.status.json"
    receipt.write_text(
        json.dumps(
            {
                "output_schema_version": 1,
                "state": "completed",
                "catalog_sha256": hashlib.sha256(catalog.read_bytes()).hexdigest(),
                "table_sha256": hashlib.sha256(table.read_bytes()).hexdigest(),
                "observed_fields": {"a": ["score"]},
            }
        )
    )
    products = {
        "import.saved": {
            "type": "votu_features@1",
            "table": str(table),
            "status": str(receipt),
            "fields": {"score": {"type": "number", "unit": "records", "compatibility_name": "toy_score"}},
        }
    }
    out = tmp_path / "output"
    subprocess.run(
        [
            sys.executable,
            "-B",
            str(SCRIPT),
            "--catalog",
            str(catalog),
            "--products-json",
            json.dumps(products),
            "--outdir",
            str(out),
        ],
        check=True,
        capture_output=True,
        text=True,
    )
    header = (out / "annotation.tsv").read_bytes().split(b"\r\n")[0].split(b"\t")
    assert b"toy_score" not in header
    assert "import.saved.score" in (out / "features.tsv").read_text().splitlines()[0].split("\t")
