"""The default configuration reads complete inputs through the typed readers, which refuse edge inputs.

Since the plugin refactor, `result_summary` binds a reader for every source whose reader inputs are
complete (`CTX.summary_adapters`); on b0d1969 that needed `table_adapters`. Valid inputs give the same
bytes on both routes (test_summary_bundle_routing, test_result_summary). The inputs below passed the
older direct-table route and now stop the summary with a message naming the problem.
"""

import hashlib
import json
import subprocess
import sys
from pathlib import Path

import pytest

from retained_summary_test_support import retained_input_args

ROOT = Path(__file__).resolve().parents[1]
SUMMARY = ROOT / "modules/result_summary/scripts/retained_build.py"


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def blank_genomad_name(tmp_path):
    table = tmp_path / "taxonomy.tsv"
    table.write_text("seq_name\tlineage\nv1\tViruses;Realm\n\tViruses;Realm;Kingdom\n")
    return {"genomad": str(table)}, {"genomad": str(table)}, "blank seq_name in genomad input"


def blank_dramv_scaffold(tmp_path):
    table = tmp_path / "annotations.tsv"
    table.write_text("gene\tscaffold\tkegg_hit\nv1_1\tv1\tK00001\nv1_2\t\tK00002\n")
    return {"dramv": str(table)}, {"dramv": str(table)}, "blank scaffold in DRAM-v table"


def iphop_record(tmp_path, change):
    """A host_prediction record that no longer matches its native folder or the selected catalog."""
    folder = tmp_path / "host_prediction/prediction"
    native = folder / "native"
    native.mkdir(parents=True)
    genus = native / "Host_prediction_to_genus_m90.tsv"
    genus.write_text(
        "Virus\tHost genus\tConfidence score\tList of methods\nv1\td__Bacteria;g__HostA\t94\tblast\n"
    )
    genome = native / "Host_prediction_to_genome_m90.tsv"
    genome.write_text("Virus\tHost genome\nv1\tGB_GCA_000001.1\n")
    record = folder / "predictions.json"
    record.write_text(
        json.dumps(
            {
                "schema_version": 1,
                "status": "completed",
                "query_sha256": digest(tmp_path / "catalog.fna"),
                "files": [{"path": str(path), "sha256": digest(path)} for path in (genus, genome)],
            }
        )
    )
    if change == "genome":  # the older reader checked only the genus table's checksum
        genome.write_text("Virus\tHost genome\nv1\tGB_GCA_000002.1\n")
        message = "iPHoP output checksum differs"
    else:  # the record was written for another catalog; the older reader did not compare them
        (tmp_path / "catalog.fna").write_text(">v1\nACGT\n>v2\nAAAT\n")
        message = "iPHoP query checksum differs from the selected catalog"
    # The rule adds the record's own native folder when it binds the iPHoP reader (annotation_view.smk).
    readers = {"iphop_record": str(record), "iphop_native": str(native)}
    return readers, {"iphop_record": str(record)}, message


def iphop_genome_changed(tmp_path):
    return iphop_record(tmp_path, "genome")


def iphop_record_for_another_catalog(tmp_path):
    return iphop_record(tmp_path, "catalog")


EDGE_INPUTS = [
    blank_genomad_name,
    blank_dramv_scaffold,
    iphop_genome_changed,
    iphop_record_for_another_catalog,
]


def summarize(tmp_path, args, out):
    command = [sys.executable, str(SUMMARY), "--catalog", str(tmp_path / "catalog.fna"), *args]
    command += ["--metadata", "", "--out", str(out)]
    return subprocess.run(command, capture_output=True, text=True)


@pytest.mark.parametrize("edge", EDGE_INPUTS, ids=lambda edge: edge.__name__)
def test_default_readers_refuse_edge_inputs_the_direct_route_accepted(tmp_path, edge):
    (tmp_path / "catalog.fna").write_text(">v1\nACGT\n>v2\nAAAA\n")
    reader_sources, direct_sources, message = edge(tmp_path)

    default = tmp_path / "default"
    refused = summarize(tmp_path, retained_input_args(reader_sources), default)
    assert refused.returncode != 0, (default / "annotation.tsv").read_text()
    assert message in refused.stderr
    assert not (default / "annotation.tsv").exists() and not (default / "status.json").exists()

    # The same file on the route the default configuration took before (b0d1969, `table_adapters: []`).
    direct = tmp_path / "direct"
    accepted = summarize(tmp_path, retained_input_args(direct_sources, readers=()), direct)
    assert accepted.returncode == 0, accepted.stderr


def test_imgvr_hits_without_metadata_still_take_the_direct_route(tmp_path):
    """The IMG/VR reader needs the hits and their metadata together; hits alone keep the saved reader."""
    (tmp_path / "catalog.fna").write_text(">v1\nACGT\n>v2\nAAAA\n")
    hits = tmp_path / "imgvr.tsv"
    hits.write_text("v1\tu1|ref\t96\t4\t0\t0\t1\t4\t1\t4\t1e-20\t200\t4\t4\n")
    args = retained_input_args({"imgvr": str(hits)})
    assert json.loads(args[1])["tables"] == {"imgvr": {"path": str(hits), "reader": "saved"}}
    out = tmp_path / "out"
    result = summarize(tmp_path, args, out)
    assert result.returncode == 0, result.stderr
    header, first, second = (out / "annotation.tsv").read_text().splitlines()
    rows = [dict(zip(header.split("\t"), line.split("\t"))) for line in (first, second)]
    assert [(row["imgvr_uvig"], row["imgvr_state"]) for row in rows] == [
        ("u1", "completed"),
        ("", "completed"),
    ]
