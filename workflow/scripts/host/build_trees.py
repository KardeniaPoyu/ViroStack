#!/usr/bin/env python3
"""Build GTDB de novo host trees while recording input and compatibility evidence."""

import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import tempfile


def digest(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def build(args):
    evidence = json.loads(Path(args.compatibility).read_text())
    if (
        evidence.get("gtdb_release") != args.release
        or evidence.get("database_manifest_sha256") != digest(args.database_manifest)
        or evidence.get("gtdb_manifest_sha256") != digest(args.gtdb_manifest)
        or not isinstance(evidence.get("basis"), str)
        or not evidence["basis"].strip()
    ):
        raise ValueError(
            "Compatibility evidence must name GTDB release, GTDB and iPHoP manifest SHA256 values and its documented basis"
        )
    metadata = Path(args.database) / "metadata/metadata.txt"
    if "VERSION_DATA=" + args.release not in metadata.read_text().splitlines():
        raise ValueError("GTDB database metadata release does not match configured release")
    genomes = sorted(p for p in Path(args.genomes).iterdir() if p.suffix in {".fa", ".fna", ".fasta"})
    if not genomes or len({p.stem for p in genomes}) != len(genomes):
        raise ValueError("MAG genomes must have unique basenames")
    with Path(args.taxonomy).open(newline="") as f:
        r = csv.DictReader(f, delimiter="\t")
        if not {"mag_id", "taxonomy"} <= set(r.fieldnames or []):
            raise ValueError("Taxonomy requires mag_id and taxonomy columns")
        records = list(r)
    ids = [r["mag_id"] for r in records]
    if len(ids) != len(set(ids)) or set(ids) != {p.stem for p in genomes}:
        raise ValueError("Taxonomy IDs must match MAG basenames exactly")
    domains = {r["taxonomy"].split(";")[0] for r in records}
    if not domains or not domains <= {"d__Bacteria", "d__Archaea"}:
        raise ValueError("Every MAG needs a classified bacterial or archaeal domain")
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=out.parent, prefix="host-genomes-") as temp:
        for genome in genomes:
            shutil.copyfile(genome, Path(temp) / (genome.stem + ".fa"))
        for domain, flag, outgroup in [
            ("d__Bacteria", "bacteria", args.bacteria_outgroup),
            ("d__Archaea", "archaea", args.archaea_outgroup),
        ]:
            if domain not in domains:
                continue
            if not outgroup:
                raise ValueError("Missing release-specific " + flag + " outgroup")
            env = dict(os.environ, GTDBTK_DATA_PATH=str(args.database))
            subprocess.run(
                [
                    "gtdbtk",
                    "de_novo_wf",
                    "--genome_dir",
                    temp,
                    "--" + flag,
                    "--outgroup_taxon",
                    outgroup,
                    "--out_dir",
                    str(out),
                    "--cpus",
                    str(args.threads),
                    "--extension",
                    "fa",
                    "--force",
                ],
                env=env,
                check=True,
            )
    trees = sorted(out.glob("**/*.decorated.tree"))
    if not trees:
        raise ValueError("No decorated host trees")
    manifest = {
        "schema_version": 1,
        "gtdb_release": args.release,
        "database_manifest_sha256": digest(args.database_manifest),
        "gtdb_manifest_sha256": digest(args.gtdb_manifest),
        "compatibility_evidence_sha256": digest(args.compatibility),
        "taxonomy_sha256": digest(args.taxonomy),
        "genomes": {p.name: digest(p) for p in genomes},
        "trees": {str(p.relative_to(out)): digest(p) for p in trees},
    }
    Path(args.manifest).write_text(json.dumps(manifest, indent=2) + "\n")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in (
        "genomes",
        "taxonomy",
        "database",
        "database-manifest",
        "gtdb-manifest",
        "compatibility",
        "release",
        "out",
        "manifest",
    ):
        p.add_argument("--" + name, required=True)
    p.add_argument("--bacteria-outgroup", default="")
    p.add_argument("--archaea-outgroup", default="")
    p.add_argument("--threads", type=int, default=1)
    build(p.parse_args())


if __name__ == "__main__":
    main()
