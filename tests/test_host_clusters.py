import argparse
import csv
import gzip
import importlib.util
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]


def module(name, path):
    spec = importlib.util.spec_from_file_location(name, ROOT / path)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


host = module("host_build_trees", "workflow/scripts/host/build_trees.py")
vc = module("vcontact3_products", "modules/gene_sharing/scripts/vcontact3_products.py")


def test_host_tree_protocol_and_identity(tmp_path, monkeypatch):
    mags = tmp_path / "mags"
    mags.mkdir()
    (mags / "x.fna").write_text(">x\nACGT\n")
    tax = tmp_path / "tax.tsv"
    tax.write_text("mag_id\ttaxonomy\nx\td__Bacteria;p__X\n")
    db = tmp_path / "db"
    (db / "metadata").mkdir(parents=True)
    (db / "metadata/metadata.txt").write_text("VERSION_DATA=r232\n")
    base = tmp_path / "base.json"
    base.write_text("{}")
    evidence = tmp_path / "compat.json"
    evidence.write_text(
        json.dumps(
            {
                "gtdb_release": "r232",
                "database_manifest_sha256": host.digest(base),
                "gtdb_manifest_sha256": host.digest(base),
                "basis": "user-supplied release documentation",
            }
        )
    )
    out = tmp_path / "out"
    manifest = tmp_path / "trees.json"
    args = argparse.Namespace(
        genomes=str(mags),
        taxonomy=str(tax),
        database=str(db),
        database_manifest=str(base),
        gtdb_manifest=str(base),
        compatibility=str(evidence),
        release="r232",
        out=str(out),
        manifest=str(manifest),
        bacteria_outgroup="p__Outgroup",
        archaea_outgroup="",
        threads=4,
    )
    calls = []

    def fake_run(argv, env, check):
        calls.append((argv, env["GTDBTK_DATA_PATH"], check))
        assert (Path(argv[argv.index("--genome_dir") + 1]) / "x.fa").exists()
        (out / "gtdbtk.bac.decorated.tree").write_text("(x);")

    monkeypatch.setattr(host.subprocess, "run", fake_run)
    host.build(args)
    assert calls[0][0][0:2] == ["gtdbtk", "de_novo_wf"]
    assert calls[0][0][calls[0][0].index("--outgroup_taxon") + 1] == "p__Outgroup"
    assert calls[0][1:] == (str(db), True)
    result = json.loads(manifest.read_text())
    assert result["genomes"] == {"x.fna": host.digest(mags / "x.fna")}
    assert result["trees"]["gtdbtk.bac.decorated.tree"] == host.digest(out / "gtdbtk.bac.decorated.tree")
    evidence.write_text(
        json.dumps({"gtdb_release": "r232", "database_manifest_sha256": "wrong", "basis": "x"})
    )
    with pytest.raises(ValueError, match="Compatibility evidence"):
        host.build(args)


def native_assignment_case(tmp_path, with_omission=False):
    catalog = tmp_path / "catalog.fa"
    catalog.write_text(">v1\nACGT\n" + (">v2\nACGT\n" if with_omission else ""))
    refs = tmp_path / "refs.txt"
    refs.write_text("ref1\n")
    native = tmp_path / "native"
    (native / "exports/networks").mkdir(parents=True)
    fields = ["Genome", "Reference"] + [r + "_prediction" for r in vc.RANKS]
    path = native / "exports/final_assignments.csv"
    with path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        w.writerow({"Genome": "v1", "Reference": "false", "genus_prediction": "a|b"})
        w.writerow({"Genome": "ref1", "Reference": "true"})
    (native / "exports/performance_metrics.csv").write_text("metric\n")
    (native / "exports/networks/a.graphml").write_text("<graphml/>")
    log = tmp_path / "tool.log"
    log.write_text("vConTACT3 3.2.4 finished successfully!")
    inp = tmp_path / "input.json"
    inp.write_text(json.dumps({"sha256": vc.digest(catalog), "sequences": 2 if with_omission else 1}))
    out = tmp_path / "accepted"
    return catalog, native, refs, log, inp, out, path


def test_native_assignment_evidence_keeps_ids_and_ambiguity(tmp_path):
    catalog, native, refs, log, inp, out, path = native_assignment_case(tmp_path)
    vc.accept(catalog, native, refs, log, inp, out)
    summary = tmp_path / "summary"
    vc.summarize(catalog, native, refs, out / "vcontact3_accepted.json", summary)
    with (summary / "prediction_evidence.tsv").open() as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    genus = next(r for r in rows if r["rank"] == "genus")
    assert (genus["votu_id"], genus["prediction"], genus["status"]) == ("v1", "a|b", "ambiguous")
    path.write_text(path.read_text().replace("a|b", "changed"))
    with pytest.raises(ValueError, match="changed"):
        vc.summarize(catalog, native, refs, out / "vcontact3_accepted.json", summary)


def native_id_evidence(native, monkeypatch, nucleotide_ids, protein_genome_ids):
    nucleotide_table = native / "catalog.nucl.parquet"
    nucleotide_table.write_text(json.dumps(nucleotide_ids))
    gene_table = native / "catalog.g2g.parquet"
    gene_table.write_text(json.dumps(protein_genome_ids))
    monkeypatch.setattr(vc, "native_genome_ids", lambda path: json.loads(path.read_text()))
    return nucleotide_table, gene_table


def test_vcontact_records_an_omitted_query_without_predicted_proteins(tmp_path, monkeypatch):
    catalog, native, refs, log, inp, out, path = native_assignment_case(tmp_path, with_omission=True)
    native_id_evidence(native, monkeypatch, ["v1", "v2"], ["v1", "v1"])
    original = path.read_bytes()
    record = vc.accept(catalog, native, refs, log, inp, out)
    assert record["query_rows"] == 1
    assert record["omitted_queries"]["ids"] == ["v2"]
    assert record["omitted_queries"]["reason"] == "no_predicted_protein"
    assert {"catalog.g2g.parquet", "catalog.nucl.parquet"} <= record["files"].keys()
    receipt = out / "vcontact3_accepted.json"

    summary = tmp_path / "summary"
    vc.summarize(catalog, native, refs, receipt, summary)
    assert json.loads((summary / "summary.json").read_text())["omitted_query_ids"] == ["v2"]
    with (summary / "query_assignments.tsv").open() as handle:
        assert [row["Genome"] for row in csv.DictReader(handle, delimiter="\t")] == ["v1"]
    assert path.read_bytes() == original

    imported = tmp_path / "imported" / "native"
    vc.import_native(catalog, native, receipt, refs, imported)
    vc.summarize(catalog, imported, refs, imported.parent / "vcontact3_manifest.json", summary)
    assert json.loads((summary / "summary.json").read_text())["omitted_query_ids"] == ["v2"]


@pytest.mark.parametrize(
    ("nucleotides", "proteins"),
    [(["v1", "v2"], ["v1", "v2"]), (["v1"], ["v1"]), (None, None)],
)
def test_vcontact_rejects_an_unexplained_missing_query(tmp_path, monkeypatch, nucleotides, proteins):
    catalog, native, refs, log, inp, out, _ = native_assignment_case(tmp_path, with_omission=True)
    if nucleotides is not None:
        native_id_evidence(native, monkeypatch, nucleotides, proteins)
    with pytest.raises(ValueError, match="Missing input catalog IDs"):
        vc.accept(catalog, native, refs, log, inp, out)
    assert not (out / "vcontact3_accepted.json").exists()


def test_vcontact_summary_rejects_changed_omission_evidence(tmp_path, monkeypatch):
    catalog, native, refs, log, inp, out, _ = native_assignment_case(tmp_path, with_omission=True)
    _, gene_table = native_id_evidence(native, monkeypatch, ["v1", "v2"], ["v1"])
    vc.accept(catalog, native, refs, log, inp, out)
    gene_table.write_text('["v2"]')  # Same number of bytes, different evidence.
    with pytest.raises(ValueError, match="Native v3 file changed"):
        vc.summarize(catalog, native, refs, out / "vcontact3_accepted.json", tmp_path / "summary")


@pytest.mark.parametrize("compressed", [False, True])
def test_vcontact_run_uses_source_cpu_protocol(tmp_path, monkeypatch, compressed):
    sys.path.insert(0, str(ROOT / "workflow/scripts/clusters"))
    runner = module("vc_runner", "modules/gene_sharing/scripts/run_vcontact3.py")
    catalog = tmp_path / ("v.fa.gz" if compressed else "v.fa")
    sequence = b">virus\nACGT\n"
    catalog.write_bytes(gzip.compress(sequence) if compressed else sequence)
    refs = tmp_path / "refs"
    refs.write_text("ref\n")
    args = argparse.Namespace(
        catalog=str(catalog),
        database=str(tmp_path / "db"),
        references=str(refs),
        native=str(tmp_path / "native"),
        accepted=str(tmp_path / "accepted"),
        input_receipt=str(tmp_path / "input.json"),
        log=str(tmp_path / "logs/native.log"),
        threads=6,
    )
    calls = []

    def fake_run(argv, **kwargs):
        calls.append(argv)
        if argv[1] == "version":
            return argparse.Namespace(stdout="vConTACT3 3.2.4")
        query = Path(argv[argv.index("--nucleotide") + 1])
        assert query.read_bytes() == sequence
        assert (query == catalog) is not compressed
        kwargs["stdout"].write("vConTACT3 3.2.4 finished successfully!")

    accepted = []
    monkeypatch.setattr(runner.subprocess, "run", fake_run)
    monkeypatch.setattr(runner, "accept", lambda *a: accepted.append(a))
    runner.run(args)
    assert calls[1] == [
        "vcontact3",
        "run",
        "--nucleotide",
        calls[1][3] if compressed else str(catalog),
        "--output",
        args.native,
        "--db-path",
        args.database,
        "--db-version",
        "232",
        "--db-domain",
        "prokaryotes",
        "--threads",
        "6",
        "--reduce-memory",
        "--no-progress",
        "--exports",
        "graphml",
        "profiles",
    ]
    receipt = json.loads(Path(args.input_receipt).read_text())
    assert accepted and receipt["sequences"] == 1 and receipt["sha256"] == vc.digest(catalog)


def test_native_dry_runs(tmp_path):
    snakemake = shutil.which("snakemake")
    if not snakemake:
        pytest.skip("Snakemake unavailable")
    (tmp_path / "samples.tsv").write_text("sample\ns\n")
    (tmp_path / "virus.fa").write_text(">v\nACGT\n")
    (tmp_path / "mags").mkdir()
    (tmp_path / "mags/g.fa").write_text(">g\nACGT\n")
    (tmp_path / "taxonomy.tsv").write_text("mag_id\ttaxonomy\ng\td__Bacteria\n")
    (tmp_path / "base.json").write_text("{}")
    (tmp_path / "compat.json").write_text("{}")
    for name in ("iphop", "gtdb", "vc"):
        (tmp_path / name).mkdir()
    (tmp_path / "vc/v232").mkdir()
    (tmp_path / "vc/v232/RefSeq.232.g2g.parquet").touch()
    (tmp_path / "databases.yaml").write_text(
        yaml.safe_dump(
            {
                "iphop": {"path": "iphop", "manifest": "base.json"},
                "gtdb": {"path": "gtdb", "manifest": "base.json"},
                "vcontact3": {"path": "vc", "version": 232},
            }
        )
    )
    config = {
        "schema_version": 1,
        "project": {"id": "demo", "root": str(tmp_path)},
        "assay": "metagenome",
        "samples": "samples.tsv",
        "run": {"directory": "runs/x"},
        "databases": "databases.yaml",
        "inputs": {"viral_catalog": "virus.fa", "mags": "mags"},
        "modules": {
            "host_prediction": {
                "enabled": True,
                "parameters": {
                    "mode": "custom",
                    "build_trees": True,
                    "taxonomy": "taxonomy.tsv",
                    "gtdb_release": "r232",
                    "compatibility_evidence": "compat.json",
                    "bacteria_outgroup": "p__Out",
                },
            },
            "gene_sharing": {"enabled": True},
        },
    }
    file = tmp_path / "config.yaml"
    file.write_text(yaml.safe_dump(config))
    cmd = [
        snakemake,
        "-s",
        str(ROOT / "workflow/Snakefile"),
        "--configfile",
        str(file),
        "--directory",
        str(tmp_path),
        "--runtime-source-cache-path",
        str(tmp_path / ".cache"),
        "--cores",
        "4",
        "--dry-run",
        "--rerun-triggers",
        "mtime",
    ]
    p = subprocess.run(cmd, capture_output=True, text=True, timeout=90)
    assert p.returncode == 0, p.stdout + p.stderr
    for name in (
        "host_build_trees",
        "host_custom_database",
        "gene_sharing_references",
        "gene_sharing_run",
        "gene_sharing_summary",
    ):
        assert "rule " + name + ":" in p.stdout

    (tmp_path / "trees").mkdir()
    (tmp_path / "trees/tree.decorated.tree").write_text("(g);")
    (tmp_path / "tree_manifest.json").write_text("{}")
    config["modules"] = {
        "host_prediction": {
            "enabled": True,
            "parameters": {"mode": "custom", "gtdb_trees": "trees", "tree_manifest": "tree_manifest.json"},
        }
    }
    file.write_text(yaml.safe_dump(config))
    p = subprocess.run(cmd, capture_output=True, text=True, timeout=90)
    assert p.returncode == 0, p.stdout + p.stderr
    assert "rule host_custom_database:" in p.stdout
    assert "rule host_build_trees:" not in p.stdout
