"""Projection of retained annotation tables into catalog-bound feature products."""

import csv
import hashlib
import json
import subprocess
import sys
from pathlib import Path

import pytest
import yaml

MODULE = Path(__file__).resolve().parents[1]
MANIFEST = MODULE / "module.yaml"
PUBLISH = MODULE / "scripts/publish.py"
CATALOG = ">v1\nACGT\n>v2\nAAAA\n"


def native_projection(tmp_path, tool, source, *, catalog=CATALOG, state="succeeded", options=()):
    catalog_path = tmp_path / "catalog.fna"
    native = tmp_path / "native.tsv"
    producer_status = tmp_path / "producer.json"
    table = tmp_path / "features.tsv"
    status = tmp_path / "features.status.json"
    catalog_path.write_text(catalog)
    native.write_text(source)
    status_contents = json.dumps({"state": state}) + "\n"
    producer_status.write_text(status_contents)
    command = [
        sys.executable,
        str(PUBLISH),
        "--tool",
        tool,
        "--catalog",
        str(catalog_path),
        "--native",
        str(native),
        "--source-status",
        str(producer_status),
        "--manifest",
        str(MANIFEST),
        "--table",
        str(table),
        "--status",
        str(status),
        *options,
    ]
    result = subprocess.run(command, check=False, capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    assert native.read_text() == source
    assert producer_status.read_text() == status_contents
    declaration = yaml.safe_load(MANIFEST.read_text())["provides"][tool]
    with table.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        assert reader.fieldnames == ["votu", *declaration["fields"]]
        rows = list(reader)
    receipt = json.loads(status.read_text())
    assert receipt["origin"] == "this_run"
    assert receipt["catalog_sha256"] == hashlib.sha256(catalog_path.read_bytes()).hexdigest()
    assert receipt["table_sha256"] == hashlib.sha256(table.read_bytes()).hexdigest()
    return rows, receipt


@pytest.mark.parametrize(
    ("tool", "source", "expected"),
    [
        (
            "genomad",
            "seq_name\tlineage\tagreement\ttaxid\nv1\tViruses;ToyRealm\t0.80\t100\n",
            {"realm": "ToyRealm", "class": "ToyRealm_Unclassified", "agreement": "0.80", "taxid": "100"},
        ),
        (
            "phabox",
            "Accession\tLineage\tTYPE\tPhaTYPScore\tHost\tCHERRYScore\n"
            "v1\tclass:ToyClass;family:ToyFamily\ttemperate\t0.70\tToyHost\t0.60\n",
            {
                "class": "ToyClass",
                "family": "ToyFamily",
                "lifestyle": "temperate",
                "lifestyle_score": "0.70",
                "host": "ToyHost",
                "host_score": "0.60",
            },
        ),
        (
            "eggnog",
            "#query\tCOG_category\tPreferred_name\tKEGG_ko\nv1_1\tAB\tToyLabel\tko:K00001,ko:K00002\n",
            {"gene_count": "1", "cog_category_count": "2", "preferred_names": "ToyLabel", "ko_count": "2"},
        ),
        (
            "dramv",
            "scaffold\tko_id\tamg_flags\tis_transposon\trank\n"
            "v1\tK00001,K00002\tM\tfalse\tA\n"
            "v1\tK00002\tMT\ttrue\tB\n",
            {
                "gene_count": "2",
                "ko_count": "2",
                "amg_gene_count": "1",
                "metabolic_gene_count": "2",
                "transposon_count": "1",
                "rank_summary": "A:1;B:1",
            },
        ),
    ],
)
def test_existing_tables_project_known_catalog_rows_without_mutation(tmp_path, tool, source, expected):
    (row,), receipt = native_projection(tmp_path, tool, source)
    assert row["votu"] == "v1"
    assert {key: row[key] for key in expected} == expected
    assert receipt["state"] == receipt["source_state"] == "completed"


def test_imgvr_projection_uses_the_supplied_existing_thresholds(tmp_path):
    source = "v1\tToyTarget\t96\t4\t0\t0\t1\t4\t1\t4\t1e-8\t50\t4\t4\n"
    (row,), receipt = native_projection(
        tmp_path, "imgvr", source, options=("--identity", "97", "--coverage", "85")
    )
    assert row["subject"] == "ToyTarget"
    assert row["pident"] == "96.0" and row["qcov"] == "1.0"
    assert row["evalue"] == "1e-8" and row["best_target_qualifies"] == "false"
    assert receipt["source_state"] == "completed"


@pytest.mark.parametrize(("catalog", "state"), [(CATALOG, "no_hits"), ("", "empty_candidates")])
def test_eggnog_without_proteins_keeps_original_source_state(tmp_path, catalog, state):
    rows, receipt = native_projection(tmp_path, "eggnog", "status\n", catalog=catalog, state="no_candidates")
    assert rows == []
    assert receipt["state"] == state and receipt["source_state"] == "empty_candidates"
