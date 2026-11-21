"""Typed projections of synthetic, saved reports have no native tool dependency."""

import json
from pathlib import Path
import subprocess
import sys

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow/scripts"))
from lib.content_hash import file_sha256  # noqa: E402
from lib.contracts import schema_registry, validate_product  # noqa: E402
from lib.tables import read_tsv  # noqa: E402


def write(path, value):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(value)
    return path


def run(tmp_path, module, catalog, source, inputs, *, host=False):
    table, status = tmp_path / "new/features.tsv", tmp_path / "new/features.json"
    links, links_status = tmp_path / "new/links.tsv", tmp_path / "new/links.json"
    args = {"catalog": catalog, "source": source, "table": table, "status": status, **inputs}
    if host:
        args.update({"links": links, "links-status": links_status})
    originals = {path: path.read_bytes() for path in (catalog, source, *inputs.values())}
    argv = [arg for option, path in args.items() for arg in ("--" + option, str(path))]
    result = subprocess.run(
        [sys.executable, "-B", str(ROOT / "modules" / module / "scripts/products.py"), *argv],
        cwd=tmp_path,
        capture_output=True,
        text=True,
        timeout=30,
    )
    assert result.returncode == 0, result.stdout + result.stderr
    assert {path: path.read_bytes() for path in originals} == originals
    return (table, status, links, links_status) if host else (table, status)


def receipt(path, table, catalog, *, state, source_state):
    record = json.loads(path.read_text())
    assert record["state"] == state and record["source_state"] == source_state
    assert record["origin"] == "this_run"
    assert record["catalog_sha256"] == file_sha256(catalog)
    assert record["table_sha256"] == file_sha256(table)
    validate_product(path, schema_registry(ROOT / "schemas")["status@1"])


def valid_links(path):
    references = {"votu_catalog@1": {"representatives": [{"votu": "vtoy"}]}}
    result = validate_product(path, schema_registry(ROOT / "schemas")["host_links@1"], references=references)
    return result[""]


def test_saved_host_modes_and_scores_appear_as_distinct_links(tmp_path):
    catalog = write(tmp_path / "catalog.fna", ">vtoy\nACGT\n")
    report = write(
        tmp_path / "prediction/native/Host_prediction_to_genus_m90.tsv",
        "Virus\tHost genus\tConfidence score\tList of methods\nvtoy\tg__Fixture\t91.50\tSaved-method\n",
    )
    record = write(
        tmp_path / "prediction/predictions.json",
        json.dumps(
            {
                "status": "completed",
                "query_sha256": file_sha256(catalog),
                "files": [{"path": str(report), "sha256": file_sha256(report)}],
            }
        ),
    )
    source = write(
        tmp_path / "virus_host_evidence.tsv",
        "virus_id\tdatabase_mode\tnative_prediction\n"
        'vtoy\tdefault\t{"Host genus":"g__Fixture","Confidence score":"91.50","List of methods":"Saved-method"}\n'
        'vtoy\tcustom_MAG_genome\t{"Host genome":"toy_mag"}\n',
    )
    table, status, links, link_status = run(
        tmp_path, "host_prediction", catalog, source, {"record": record}, host=True
    )
    (feature,) = read_tsv(table)[1]
    assert feature["host_lineage"] == "g__Fixture" and feature["confidence_score"] == "91.50"
    rows = valid_links(links)
    assert [(row["host_id"], row["host_rank"], row["source"], row["score"]) for row in rows] == [
        ("g__Fixture", "genus", "iphop:default", 91.5),
        ("toy_mag", "genome", "iphop:custom_MAG_genome", None),
    ]
    assert read_tsv(links)[1][0]["score"] == "91.50"
    receipt(status, table, catalog, state="completed", source_state="completed")
    receipt(link_status, links, catalog, state="completed", source_state="completed")


@pytest.mark.parametrize("predicted", [True, False])
def test_saved_independent_host_rows_keep_native_state_and_missing_scores(tmp_path, predicted):
    catalog = write(tmp_path / "catalog.fna", ">vtoy\nACGT\n")
    status_word = "completed" if predicted else "no_hits"
    host, level, rank, row_state = (
        ("saved-host", "4", "family_or_order", "predicted")
        if predicted
        else ("", "", "", "no_spacer_match_at_threshold")
    )
    native = write(
        tmp_path / "host_evidence.tsv",
        "virus_id\thost\tnative_level\thost_rank\tmethod\tstatus\n"
        f"vtoy\t{host}\t{level}\t{rank}\tCrisprOpenDB\t{row_state}\n",
    )
    source_status = write(tmp_path / "source.json", json.dumps({"state": status_word}))
    table, status, links, links_status = run(
        tmp_path, "crispr_host_prediction", catalog, native, {"source-status": source_status}, host=True
    )
    (feature,) = read_tsv(table)[1]
    assert (feature["host"], feature["native_level"], feature["host_rank"], feature["status"]) == (
        host,
        level,
        rank,
        row_state,
    )
    receipt(status, table, catalog, state="completed", source_state=status_word)
    receipt(links_status, links, catalog, state=status_word, source_state=status_word)
    rows = valid_links(links)
    if predicted:
        (edge,) = rows
        assert (edge["host_id"], edge["host_rank"], edge["method"], edge["score"]) == (
            "saved-host",
            "family_or_order",
            "CrisprOpenDB",
            None,
        )
    else:
        assert not rows


def test_saved_quality_and_flags_keep_nulls_instead_of_numerical_zeros(tmp_path):
    catalog = write(tmp_path / "catalog.fna", ">vtoy\nACGT\n")
    quality = write(
        tmp_path / "quality_summary.tsv",
        "contig_id\tcheckv_quality\tcompleteness\tcontamination\nvtoy\tNot-determined\tNA\t0\n",
    )
    quality_status = write(tmp_path / "checkv.json", '{"state":"succeeded"}\n')
    table, status = run(tmp_path, "catalog_quality", catalog, quality, {"source-status": quality_status})
    (row,) = read_tsv(table)[1]
    assert (row["checkv_quality"], row["completeness"], row["contamination"]) == ("Not-determined", "NA", "0")
    receipt(status, table, catalog, state="completed", source_state="completed")

    flag_root = tmp_path / "flags"
    flags = write(
        flag_root / "votu_flags.tsv",
        "votu\tlikely_bacterial\tplasmid_like\tflags\treason\nvtoy\tunresolved\tfalse\t\tmissing evidence\n",
    )
    flags_status = write(flag_root / "source.json", '{"state":"completed"}\n')
    table, status = run(flag_root, "contamination_flags", catalog, flags, {"source-status": flags_status})
    (row,) = read_tsv(table)[1]
    assert {key: row[key] for key in ("votu", "likely_bacterial", "plasmid_like", "flags", "reason")} == {
        "votu": "vtoy",
        "likely_bacterial": "unresolved",
        "plasmid_like": "false",
        "flags": "",
        "reason": "missing evidence",
    }
    assert (row["genomad_virus_score"], row["genomad_chromosome_score"], row["ribosomal_protein_genes"]) == (
        "",
        "",
        "",
    )
    receipt(status, table, catalog, state="completed", source_state="completed")


def test_empty_catalog_quality_projects_header_only_without_running_checkv(tmp_path):
    catalog = write(tmp_path / "empty.fna", "")
    quality = write(
        tmp_path / "quality_summary.tsv", "contig_id\tcheckv_quality\tcompleteness\tcontamination\n"
    )
    source_status = write(tmp_path / "source.json", '{"state":"no_candidates"}\n')
    table, status = run(tmp_path, "catalog_quality", catalog, quality, {"source-status": source_status})
    assert read_tsv(table)[1] == []
    receipt(status, table, catalog, state="empty_candidates", source_state="empty_candidates")
