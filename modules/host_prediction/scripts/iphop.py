#!/usr/bin/env python3
"""iPHoP adapters with explicit query identity and non-mutating custom databases."""

from __future__ import annotations

import sys as _owner_sys
from pathlib import Path as _OwnerPath

_SOURCE_CONTEXT = _OwnerPath(__file__).resolve().parents[3] / "workflow/scripts/host/iphop.py"
_owner_sys.path.insert(0, str(_SOURCE_CONTEXT.parent))

import argparse
import csv
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys

sys.path.insert(0, str(_SOURCE_CONTEXT.resolve().parents[1] / "mag"))
from fasta_qc import validate
from lib.fasta import tool_input


def digest(path):
    hasher = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            hasher.update(chunk)
    return hasher.hexdigest()


def write(path, **record):
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    Path(path).write_text(json.dumps({"schema_version": 1, **record}, indent=2) + "\n")


def validate_tree_manifest(genomes, trees, manifest, database_manifest):
    record = json.loads(Path(manifest).read_text())
    if record.get("schema_version") != 1 or not record.get("gtdb_release"):
        raise ValueError("A versioned host-tree manifest with gtdb_release is required")
    if record.get("database_manifest_sha256") != digest(database_manifest):
        raise ValueError("Host trees refer to another iPHoP base database identity")
    genomes = Path(genomes)
    trees = Path(trees).resolve()
    files = sorted(p for p in genomes.iterdir() if p.suffix in {".fa", ".fna", ".fasta"})
    if not files or len({p.stem for p in files}) != len(files):
        raise ValueError("Custom-host genomes must have unique basenames")
    observed = {p.name: digest(p) for p in files}
    if record.get("genomes") != observed:
        raise ValueError("Host-tree genome identities do not match current input genomes")
    declared = record.get("trees")
    if not isinstance(declared, dict) or not declared:
        raise ValueError("Host-tree manifest must identify actual decorated tree files")
    for relative, expected in declared.items():
        path = (trees / relative).resolve()
        if trees not in path.parents or not path.name.endswith(".decorated.tree"):
            raise ValueError("Invalid or escaping decorated-tree path")
        if digest(path) != expected:
            raise ValueError("Host tree changed: " + relative)
    return files, record


def build_custom(args):
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    files, evidence = validate_tree_manifest(
        args.genomes, args.trees, args.tree_manifest, args.database_manifest
    )
    inputs = out / "input_genomes"
    inputs.mkdir(exist_ok=True)
    for path in files:
        validate(path, out / "input_qc" / f"{path.stem}.tsv")
        target = inputs / (path.stem + ".fna")
        if target.exists() and digest(target) != digest(path):
            raise ValueError("Custom-host input changed within an existing run")
        if not target.exists():
            shutil.copyfile(path, target)
    database = out / "database"
    subprocess.run(
        [
            "iphop",
            "add_to_db",
            "--fna_dir",
            str(inputs),
            "--gtdb_dir",
            args.trees,
            "--db_dir",
            args.database,
            "--out_dir",
            str(database),
            "--num_threads",
            str(args.threads),
        ],
        check=True,
    )
    members = database / "db_infos/Host_Genomes.tsv"
    if not (database / "db").is_dir() or not members.is_file():
        raise ValueError("iPHoP did not produce a valid custom database layout")
    with members.open() as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not reader.fieldnames or "Genome" not in reader.fieldnames:
            raise ValueError("Unexpected custom database Host_Genomes schema")
        included = {row["Genome"] for row in reader}
    write(
        out / "custom_database.json",
        status="completed",
        database=str(database),
        base_database_manifest_sha256=digest(args.database_manifest),
        tree_manifest_sha256=digest(args.tree_manifest),
        gtdb_release=evidence["gtdb_release"],
        genomes=[
            {
                "id": p.stem,
                "sha256": digest(p),
                "membership": "included" if p.stem in included else "excluded_by_native_iphop",
            }
            for p in files
        ],
        interpretation="Custom and default database predictions are separate evidence, not additive confidence.",
    )


def predict(args):
    query = Path(args.query)
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    if not query.is_file():
        raise ValueError("Missing viral query FASTA")
    if not validate(query, out / "query_qc.tsv", allow_empty=True):
        (out / "native").mkdir(exist_ok=True)
        write(out / "predictions.json", status="no_viral_sequences", query_sha256=digest(query), files=[])
        return
    plain = tool_input(query, out / "query.fna")
    database = args.database
    if args.custom_record:
        record = json.loads(Path(args.custom_record).read_text())
        if record.get("status") != "completed":
            raise ValueError("Custom database has no successful construction record")
        database = record["database"]
    subprocess.run(
        [
            "iphop",
            "predict",
            "--fa_file",
            str(plain),
            "--db_dir",
            database,
            "--out_dir",
            str(out / "native"),
            "--num_threads",
            str(args.threads),
            "--no_qc",
            "--add_tsv_output",
        ],
        check=True,
    )
    files = []
    for name in ("Host_prediction_to_genus_m90.tsv", "Host_prediction_to_genome_m90.tsv"):
        path = out / "native" / name
        if not path.is_file() or not path.stat().st_size:
            raise ValueError("iPHoP did not produce required prediction table: " + name)
        files.append({"path": str(path), "sha256": digest(path)})
    write(
        out / "predictions.json",
        status="completed",
        query_sha256=digest(query),
        files=files,
        evidence="computational_host_prediction;not_experimental_infection",
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("action", choices=["custom", "predict"])
    p.add_argument("--out", required=True)
    p.add_argument("--database", required=True)
    p.add_argument("--query")
    p.add_argument("--custom-record")
    p.add_argument("--genomes")
    p.add_argument("--trees")
    p.add_argument("--tree-manifest")
    p.add_argument("--database-manifest")
    p.add_argument("--threads", type=int, default=1)
    args = p.parse_args()
    if args.action == "custom":
        if not all((args.genomes, args.trees, args.tree_manifest, args.database_manifest)):
            p.error("custom requires genomes, trees and both identity manifests")
        build_custom(args)
    else:
        if not args.query:
            p.error("predict requires --query")
        predict(args)


if __name__ == "__main__":
    main()
