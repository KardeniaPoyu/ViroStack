#!/usr/bin/env python3
"""Source MAG delivery blocks with explicit selected input files."""

import argparse
import csv
import hashlib
import json
from pathlib import Path
from integration_io import read, write


def abundance(paths, output):
    result = []
    seen = set()
    for filename in paths:
        path = Path(filename)
        sample = path.parent.name
        if sample in seen:
            raise ValueError("Duplicate abundance sample: " + sample)
        seen.add(sample)
        for r in read(path, ["Genome"])[0]:
            result.extend(
                dict(sample_id=sample, mag_id=r["Genome"], native_metric=k, value=v)
                for k, v in r.items()
                if k != "Genome"
            )
    write(output, result, ["sample_id", "mag_id", "native_metric", "value"])


def functions(mapping, sources, output):
    proteins = {}
    for row in read(mapping, ["protein_id", "mag_id"])[0]:
        if row["protein_id"] in proteins:
            raise ValueError("Duplicate protein ID")
        proteins[row["protein_id"]] = row["mag_id"]
    results = []
    for panel, path in sources.get("panels", {}).items():
        with open(path) as handle:
            for r in csv.reader(handle, delimiter="\t"):
                if len(r) < 2:
                    raise ValueError("Invalid panel hit")
                results.append([proteins[r[0]], r[0], panel, r[1], json.dumps(r[2:]), "protein_similarity"])
    if sources.get("eggnog"):
        with open(sources["eggnog"]) as handle:
            for line in handle:
                if line.startswith("#") or not line.strip():
                    continue
                r = line.rstrip().split("\t")
                if len(r) < 2:
                    raise ValueError("Invalid eggNOG annotation")
                results.append(
                    [proteins[r[0]], r[0], "eggNOG", r[1], json.dumps(r[2:]), "orthology_annotation"]
                )
    if sources.get("kofam"):
        with open(sources["kofam"]) as handle:
            for line in handle:
                if not line.startswith("*"):
                    continue
                r = line.rstrip().split("\t")
                if len(r) < 6:
                    raise ValueError("Unexpected KOfam detail-tsv schema")
                results.append(
                    [proteins[r[1]], r[1], "KOfam", r[2], json.dumps(r[3:]), "above_profile_threshold"]
                )
    fields = ["mag_id", "protein_id", "database", "annotation", "native_scores", "evidence"]
    write(output, [dict(zip(fields, r)) for r in results], fields)


def hosts(records, output):
    evidence = []
    for mode, directory, record in records:
        manifest = json.loads(Path(record).read_text())
        status = manifest.get("status")
        if status == "no_viral_sequences":
            continue
        if status != "completed":
            raise ValueError("Host prediction is not completed")
        for label, name in (
            [("default", "Host_prediction_to_genus_m90.tsv")]
            if mode == "default"
            else [
                ("custom_MAG", "Host_prediction_to_genus_m90.tsv"),
                ("custom_MAG_genome", "Host_prediction_to_genome_m90.tsv"),
            ]
        ):
            path = Path(directory) / name
            entries = [
                item
                for item in manifest.get("files", [])
                if Path(item.get("path", "")).resolve() == path.resolve()
            ]
            if len(entries) != 1 or hashlib.sha256(path.read_bytes()).hexdigest() != entries[0].get("sha256"):
                raise ValueError("Host prediction does not match its recorded identity: " + name)
            with path.open() as handle:
                reader = csv.reader(handle, delimiter="\t")
                header = next(reader)
                for r in reader:
                    if len(r) != len(header):
                        raise ValueError("Ragged host prediction row")
                    evidence.append(
                        [
                            r[0],
                            label,
                            json.dumps(dict(zip(header, r))),
                            "computational_host_prediction",
                            "not_infection_expression_or_causality;MAG_viral_contig_circularity_not_excluded",
                        ]
                    )
    fields = ["virus_id", "database_mode", "native_prediction", "evidence_level", "limitations"]
    write(output, [dict(zip(fields, r)) for r in evidence], fields)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("action", choices=["abundance", "functions", "hosts"])
    p.add_argument("--inputs", required=True)
    p.add_argument("--output", required=True)
    p.add_argument("--provenance", required=True)
    a = p.parse_args()
    d = json.loads(a.inputs)
    if a.action == "abundance":
        abundance(d["paths"], a.output)
    elif a.action == "functions":
        functions(d["mapping"], d["sources"], a.output)
    else:
        hosts(d["records"], a.output)
    if a.action == "abundance":
        files = d["paths"]
    elif a.action == "functions":
        files = [
            d["mapping"],
            *d["sources"].get("panels", {}).values(),
            *[d["sources"][k] for k in ("eggnog", "kofam") if d["sources"].get(k)],
        ]
    else:
        files = []
        for mode, directory, record in d["records"]:
            files.append(record)
            if json.loads(Path(record).read_text()).get("status") == "completed":
                names = ["Host_prediction_to_genus_m90.tsv"] + (
                    ["Host_prediction_to_genome_m90.tsv"] if mode == "custom" else []
                )
                files.extend(str(Path(directory) / name) for name in names)
    Path(a.provenance).write_text(
        json.dumps(
            {
                "inputs": [
                    {
                        "path": str(Path(f).resolve()),
                        "sha256": hashlib.sha256(Path(f).read_bytes()).hexdigest(),
                    }
                    for f in files
                ],
                "parameters": d,
                "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
            },
            indent=2,
        )
        + "\n"
    )


if __name__ == "__main__":
    main()
