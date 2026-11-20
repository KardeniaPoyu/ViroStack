"""geNomad provirus sub-regions in viral_annotation (audit V02).

geNomad's virus summary names a provirus it cut out of an input sequence ``PARENT|provirus_START_END``.
The adapter accepted only input FASTA IDs, so one provirus row stopped the whole module. The
parent's taxonomy and classification stay keyed by the parent; the sub-region keeps geNomad's ID
and is tied to its parent with its coordinates, so both identities can be looked up.

The CLI test runs ``run_tool.py`` and ``summarize.py`` as the rules call them, with a stand-in
``genomad`` on PATH that writes geNomad 1.12 table layouts.
"""

import csv
import importlib.util
import json
import os
import subprocess
import sys
from pathlib import Path

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = ROOT / "workflow/scripts/annotation"
SETTINGS = yaml.safe_load((ROOT / "modules/viral_annotation/config.yaml").read_text())
SPEC = importlib.util.spec_from_file_location("genomad_region_adapter", SCRIPTS / "run_tool.py")
adapter = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(adapter)

SUMMARY_FIELDS = [
    "seq_name",
    "length",
    "topology",
    "coordinates",
    "n_genes",
    "genetic_code",
    "virus_score",
    "fdr",
    "n_hallmarks",
    "marker_enrichment",
    "taxid",
    "taxonomy",
]
FAKE_GENOMAD = """#!{python}
import os, sys
from pathlib import Path

assert sys.argv[1] == "end-to-end"
native = Path(sys.argv[5])
tables = {{
    "query_summary/query_virus_summary.tsv": "FAKE_SUMMARY",
    "query_annotate/query_taxonomy.tsv": "FAKE_TAXONOMY",
    "query_aggregated_classification/query_aggregated_classification.tsv": "FAKE_CLASSIFICATION",
}}
for relative, variable in tables.items():
    path = native / relative
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(os.environ[variable])
"""


def summary_row(name, length, topology, coordinates, score):
    values = [name, str(length), topology, coordinates, "3", "11", score, "NA", "1", "2.5", "10239"]
    return "\t".join(values + ["Viruses;Duplodnaviria"]) + "\n"


def read(path):
    with Path(path).open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def genomad_cli(tmp_path, summary_rows):
    """viral_annotation_genomad's command on a catalog with v1 (400 bp) and v2 (300 bp)."""
    catalog = tmp_path / "catalog.fna"
    catalog.write_text(f">v1\n{'ACGT' * 100}\n>v2 parent with two proviruses\n{'TTGCA' * 60}\n")
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    fake = bin_dir / "genomad"
    fake.write_text(FAKE_GENOMAD.format(python=sys.executable))
    fake.chmod(0o755)
    env = {
        **os.environ,
        "PATH": f"{bin_dir}{os.pathsep}{os.environ['PATH']}",
        "FAKE_SUMMARY": "\t".join(SUMMARY_FIELDS) + "\n" + "".join(summary_rows),
        "FAKE_TAXONOMY": "seq_name\tlineage\tagreement\ttaxid\n"
        "v1\tViruses;Duplodnaviria\t0.9\t2731341\nv2\tViruses\t0.7\t10239\n",
        "FAKE_CLASSIFICATION": "seq_name\tchromosome_score\tplasmid_score\tvirus_score\tn_genes\n"
        "v1\t0.01\t0.02\t0.97\t4\nv2\t0.60\t0.05\t0.35\t9\n",
    }
    root = tmp_path / "results/viral_annotation"
    result = subprocess.run(
        [
            sys.executable,
            str(SCRIPTS / "run_tool.py"),
            "--tool",
            "genomad",
            "--input",
            str(catalog),
            "--database",
            str(tmp_path),
            "--output",
            str(root / "genomad"),
            "--work",
            str(tmp_path / "work/viral_annotation/genomad"),
            "--log",
            str(tmp_path / "logs/genomad.log"),
            "--threads",
            "1",
            "--settings",
            json.dumps({**SETTINGS, "tools": {**SETTINGS["tools"], "genomad": True}}),
        ],
        capture_output=True,
        text=True,
        env=env,
    )
    return result, root


def test_parent_and_provirus_regions_keep_their_own_identity(tmp_path):
    result, root = genomad_cli(
        tmp_path,
        [
            summary_row("v1", 400, "No terminal repeats", "NA", "0.97"),
            summary_row("v2|provirus_11_60", 50, "Provirus", "11-60", "0.91"),
            summary_row("v2|provirus_101_180", 80, "Provirus", "101-180", "0.88"),
        ],
    )
    assert result.returncode == 0, result.stdout + result.stderr
    out = root / "genomad"
    evidence = {row["entity_id"]: row for row in read(out / "evidence.tsv")}
    assert {
        name: (row["entity_type"], row["parent_id"], row["region_start"], row["region_end"])
        for name, row in evidence.items()
    } == {
        "v1": ("sequence", "v1", "1", "400"),
        "v2|provirus_11_60": ("provirus_region", "v2", "11", "60"),
        "v2|provirus_101_180": ("provirus_region", "v2", "101", "180"),
    }
    assert json.loads(evidence["v2|provirus_101_180"]["evidence_json"])["virus_score"] == "0.88"
    # Parent-level evidence stays keyed by the parent.
    assert [row["seq_name"] for row in read(out / "taxonomy.tsv")] == ["v1", "v2"]
    assert [row["seq_name"] for row in read(out / "classification.tsv")] == ["v1", "v2"]
    assert len(read(out / "native.tsv")) == 3
    record = json.loads((out / "status.json").read_text())
    assert record["state"] == "succeeded" and record["virus_records"] == {"sequence": 1, "provirus_region": 2}

    summary = subprocess.run(
        [sys.executable, str(SCRIPTS / "summarize.py"), "--root", str(root), "--selected", "genomad"],
        capture_output=True,
        text=True,
    )
    assert summary.returncode == 0, summary.stderr
    merged = read(root / "evidence.tsv")
    assert sorted(row["entity_id"] for row in merged if row["parent_id"] == "v2") == [
        "v2|provirus_101_180",
        "v2|provirus_11_60",
    ]


def test_provirus_of_an_unknown_parent_still_fails_the_module(tmp_path):
    result, root = genomad_cli(tmp_path, [summary_row("v9|provirus_1_50", 50, "Provirus", "1-50", "0.9")])
    assert result.returncode != 0 and "unknown input ID: v9|provirus_1_50" in result.stderr


LENGTHS = {"v1": 400, "contig|with|bars": 300}


@pytest.mark.parametrize(
    "name,coordinates,expected",
    [
        ("v1", "NA", ("sequence", "v1", 1, 400)),
        ("v1|provirus_1_400", "1-400", ("provirus_region", "v1", 1, 400)),
        ("contig|with|bars|provirus_5_9", "", ("provirus_region", "contig|with|bars", 5, 9)),
    ],
)
def test_genomad_identity(name, coordinates, expected):
    assert adapter.genomad_identity({"seq_name": name, "coordinates": coordinates}, LENGTHS) == expected


@pytest.mark.parametrize(
    "name,coordinates,message",
    [
        ("v2", "NA", "unknown input ID"),
        ("v1|provirus_0_10", "0-10", "outside its parent"),
        ("v1|provirus_300_401", "300-401", "outside its parent"),
        ("v1|provirus_50_40", "50-40", "outside its parent"),
        ("v1|provirus_10_50", "10-51", "disagrees with its coordinates"),
        ("v1|prophage_10_50", "10-50", "unknown input ID"),
    ],
)
def test_genomad_identity_rejects(name, coordinates, message):
    with pytest.raises(ValueError, match=message):
        adapter.genomad_identity({"seq_name": name, "coordinates": coordinates}, LENGTHS)


def test_a_sequence_listed_twice_is_an_error(tmp_path):
    row = summary_row("v2|provirus_11_60", 50, "Provirus", "11-60", "0.91")
    result, _ = genomad_cli(tmp_path, [row, row])
    assert result.returncode != 0 and "lists a sequence or provirus twice" in result.stderr
