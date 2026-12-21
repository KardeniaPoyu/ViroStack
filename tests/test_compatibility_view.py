"""Verify old annotation bytes from supplied typed features and sparse history."""

import csv
import hashlib
import json
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from modules.result_summary.scripts.compatibility_view import write_annotation  # noqa: E402

SCRIPT = ROOT / "modules/result_summary/scripts/compatibility_view.py"
# SHA-256 of the earlier annotation.tsv on these synthetic inputs: "empty" from b0d1969; "saved" from the
# writer before sparse columns had to be in the mapping file (90e0c94), since its two native extra headers
# are now real sparse columns of legacy-columns.json (b0d1969 gave 2886011... with unmapped names).
GOLD = {
    "saved": "2d4dd7e9b24881f936d6171d11e40cbeeca2afeaa46fd485f2f1e156df6cec6b",
    "empty": "b7d193497035fc391e3478011876861f3053e7a82baf576879494712fa4545a4",
}


def tsv(path, columns, rows):
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=columns, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    return path


def saved_fixture(tmp_path):
    """A saved comparison with a sparse contributed table and two native extra headers."""
    catalog = tmp_path / "catalog.fna"
    catalog.write_text(">z9\nACGTAC\n>a1\nAC\n")
    quality = tmp_path / "quality.tsv"
    quality.write_text(
        "contig_id\tcheckv_quality\tmystery_z\tcheckv_kmer_freq\n"
        "z9\tLow-quality\tNA\t\n"
        "a1\tHigh-quality\tqué\t0\n"
    )
    table = tmp_path / "composition.tsv"
    table.write_text("votu\tb\ta\na1\tword\t\nz9\t\t0.80\n")
    status = tmp_path / "composition.status.json"
    status.write_text(
        json.dumps(
            {
                "output_schema_version": 1,
                "state": "completed",
                "catalog_sha256": hashlib.sha256(catalog.read_bytes()).hexdigest(),
                "table_sha256": hashlib.sha256(table.read_bytes()).hexdigest(),
            }
        )
    )
    features = {
        "demo.composition": {
            "type": "votu_features@1",
            "table": str(table),
            "status": str(status),
            "fields": {
                "b": {"type": "string", "unit": "label"},
                "a": {"type": "number", "unit": "fraction"},
            },
        }
    }
    return catalog, {"checkv": str(quality)}, features


def test_compatibility_cli_matches_legacy_saved_comparison(tmp_path):
    columns = [
        "votu",
        "catalog.identity.length",
        "quality.report.quality",
        "quality.report.z",
        "quality.report.a",
        "demo.composition.a",
        "demo.composition.b",
    ]
    features = tsv(
        tmp_path / "features.tsv",
        columns,
        [
            dict(zip(columns, ("z9", "6", "Low-quality", "NA", "", "0.80", ""))),
            dict(zip(columns, ("a1", "2", "High-quality", "qué", "0", "", "word"))),
        ],
    )
    metadata = tsv(
        tmp_path / "features.columns.tsv",
        ["column", "type", "unit", "source_module", "description", "compatibility_name"],
        [
            {"column": "catalog.identity.length", "compatibility_name": "length"},
            {"column": "quality.report.quality", "compatibility_name": "checkv_quality"},
            {"column": "quality.report.a", "compatibility_name": "checkv_kmer_freq"},
            {"column": "quality.report.z"},
            {"column": "demo.composition.a"},
            {"column": "demo.composition.b"},
        ],
    )
    history = tmp_path / "history.json"
    history.write_text(
        json.dumps(
            {
                "states": {"checkv": {"state": "completed"}},
                "aliases": {"quality.report.z": "checkv_warnings"},
                "passthrough": {
                    "demo.composition.b": "demo__composition__b",
                    "demo.composition.a": "demo__composition__a",
                },
                "extras": ["checkv_warnings", "checkv_kmer_freq"],
            }
        )
    )
    output = tmp_path / "compatibility/annotation.tsv"
    result = subprocess.run(
        [
            sys.executable,
            str(SCRIPT),
            "--features",
            str(features),
            "--columns",
            str(metadata),
            "--history",
            str(history),
            "--output",
            str(output),
        ],
        capture_output=True,
        text=True,
        check=False,
    )
    assert result.returncode == 0, result.stderr
    assert hashlib.sha256(output.read_bytes()).hexdigest() == GOLD["saved"]


def test_empty_catalog_retains_the_earlier_header(tmp_path):
    output = tmp_path / "annotation.tsv"
    write_annotation(output, [], [], states={}, extras=[])
    assert hashlib.sha256(output.read_bytes()).hexdigest() == GOLD["empty"]


def test_source_and_feature_availability_remain_distinct(tmp_path):
    output = tmp_path / "annotation.tsv"
    write_annotation(
        output,
        [{"votu": "r1", "length": "4", "phabox_lifestyle": "NA"}],
        [],
        states={
            "phabox": {"state": "completed", "source_state": "no_hits"},
            "checkv": "unavailable",
            "eggnog": {"state": "no_hits", "source_state": "empty_candidates"},
        },
        extras=[],
    )
    with output.open(newline="") as stream:
        (row,) = csv.DictReader(stream, delimiter="\t")
    assert row["phabox_lifestyle"] == "NA" and row["imgvr_lineage"] == ""
    assert row["iphop_state"] == "disabled"
    assert row["phabox_state"] == "no_hits" and row["checkv_state"] == "unavailable"
    assert row["eggnog_state"] == "empty_candidates"


def test_unbound_history_or_ambiguous_alias_cannot_publish_a_view(tmp_path):
    output = tmp_path / "annotation.tsv"
    rows = [{"votu": "r1", "length": "4", "other": "7"}]
    with pytest.raises(ValueError, match="outside the annotation mapping file"):
        write_annotation(output, rows, [], states={}, extras=["unknown"])
    with pytest.raises(ValueError, match="no bound feature"):
        write_annotation(output, rows, [], states={}, extras=["checkv_warnings"])
    with pytest.raises(ValueError, match="More than one feature binds"):
        write_annotation(output, rows, [], states={}, extras=[], aliases={"other": "length"})
    assert not output.exists()
