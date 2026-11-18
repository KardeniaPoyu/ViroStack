"""Virus-MAG edges are counted once, apart from their per-sample rows (audit V15).

iPHoP predicts a virus-MAG edge once for the whole study; the join writes it into every sample, with
a row also where neither the vOTU nor the MAG was detected. Counting rows of
``virus_mag_by_sample.tsv`` therefore counted edges times samples. ``virus_mag_edges.tsv`` now has
one row per unique edge, every sample row says what was detected, and ``deliverables.tsv`` gives the
row count of each table.

Case: one global edge v1-g1 across two samples; v1 is detected in s1 only, g1 in both.
"""

import csv
import importlib.util
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "workflow/scripts/integration/integrate_mag_virome.py"
sys.path.insert(0, str(SCRIPT.parent))


def load():
    spec = importlib.util.spec_from_file_location("v15_mag_join", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def read(path):
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def inputs(tmp_path):
    files = {
        "mag_abundance": "feature_id\ts1\ts2\ng1\t12\t3\ng2\t0\t0\n",
        "taxonomy": "mag_id\ttaxonomy\ng1\td__Bacteria;g__A\ng2\td__Bacteria;g__B\n",
        "virus_abundance": "sample_id\tvotu\ttpm\ns1\tv1\t8\ns2\tv1\t0\ns1\tv2\t0\ns2\tv2\t0\n",
        "function": "mag_id\tdatabase\tannotation\tannotation_type\n",
        "evidence": "virus_id\tdatabase_mode\tnative_prediction\n"
        'v1\tcustom_MAG_genome\t{"Host genome": "g1.fa"}\n'
        'v2\tcustom_MAG_genome\t{"Host genome": "g2.fa"}\n',
    }
    paths = {}
    for name, text in files.items():
        paths[name] = tmp_path / f"{name}.tsv"
        paths[name].write_text(text)
    return paths


def test_one_global_edge_across_two_samples_is_one_edge_and_two_sample_rows(tmp_path):
    paths = inputs(tmp_path)
    out = tmp_path / "join"
    load().host_join(
        paths["evidence"],
        paths["mag_abundance"],
        paths["virus_abundance"],
        paths["taxonomy"],
        paths["function"],
        out,
    )
    by_sample = read(out / "virus_mag_by_sample.tsv")
    assert len(by_sample) == 4  # two edges x two samples, as before
    detection = {(r["virus_id"], r["sample_id"]): r["sample_detection"] for r in by_sample}
    assert detection == {
        ("v1", "s1"): "both_detected",
        ("v1", "s2"): "mag_only",
        ("v2", "s1"): "neither_detected",
        ("v2", "s2"): "neither_detected",
    }
    edges = {(r["virus_id"], r["mag_id"]): r for r in read(out / "virus_mag_edges.tsv")}
    assert set(edges) == {("v1", "g1"), ("v2", "g2")}
    v1 = edges["v1", "g1"]
    got = (
        v1["prediction_records"],
        v1["sample_rows"],
        v1["samples_virus_detected"],
        v1["samples_mag_detected"],
        v1["samples_co_detected"],
    )
    assert got == ("1", "2", "1", "2", "1")
    assert edges["v2", "g2"]["samples_co_detected"] == "0"
    assert "co_detection_is_not_host_support" in v1["limitation"]


def test_deliverables_count_edges_and_sample_rows_apart(tmp_path):
    paths = inputs(tmp_path)
    out = tmp_path / "join"
    result = subprocess.run(
        [
            sys.executable,
            str(SCRIPT),
            "hosts",
            "--evidence",
            str(paths["evidence"]),
            "--mag-abundance",
            str(paths["mag_abundance"]),
            "--virus-abundance",
            str(paths["virus_abundance"]),
            "--taxonomy",
            str(paths["taxonomy"]),
            "--function",
            str(paths["function"]),
            "--output",
            str(out),
            "--provenance",
            str(tmp_path / "join.provenance.json"),
        ],
        capture_output=True,
        text=True,
    )
    assert result.returncode == 0, result.stderr
    rows = {r["table"]: r["rows"] for r in read(out / "deliverables.tsv")}
    assert (rows["virus_mag_edges.tsv"], rows["virus_mag_by_sample.tsv"]) == ("2", "4")


def test_one_edge_from_two_prediction_records_is_still_one_edge(tmp_path):
    paths = inputs(tmp_path)
    paths["evidence"].write_text(
        "virus_id\tdatabase_mode\tnative_prediction\n"
        'v1\tcustom_MAG_genome\t{"Host genome": "g1.fa"}\n'
        'v1\tcustom_MAG_genome\t{"Host genome": "g1.fna"}\n'
    )
    out = tmp_path / "join"
    load().host_join(
        paths["evidence"],
        paths["mag_abundance"],
        paths["virus_abundance"],
        paths["taxonomy"],
        paths["function"],
        out,
    )
    edges = read(out / "virus_mag_edges.tsv")
    assert [(r["virus_id"], r["mag_id"], r["prediction_records"], r["sample_rows"]) for r in edges] == [
        ("v1", "g1", "2", "4")
    ]
    assert len(read(out / "virus_mag_by_sample.tsv")) == 4
