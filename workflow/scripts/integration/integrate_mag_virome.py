#!/usr/bin/env python3
"""Strict MAG matrix and virus/MAG evidence joins; never infer infection."""

import argparse
import csv
import json
from pathlib import Path
from integration_io import read, unique, number, write, provenance


def mag_matrix(metadata, taxonomy, paths, output):
    samples = list(unique(read(metadata, ["sample_id"])[0], "sample_id"))
    mags = unique(read(taxonomy, ["mag_id", "taxonomy"])[0], "mag_id")
    if not mags or len(paths) != len(samples):
        raise ValueError("Require representative MAGs and one abundance file per metadata sample")
    values = {}
    unmapped = []
    # Do not assume metadata order equals workflow SAMPLES order: derive sample
    # from the declared abundance path parent, and require exact sample identity.
    for path in map(Path, paths):
        sample = path.parent.name
        if sample not in samples or sample in values:
            raise ValueError("Unknown/duplicate MAG abundance sample: " + sample)
        data, fields = read(path, ["Genome"])
        metrics = [
            k for k in fields if k.endswith(" Relative Abundance (%)") or k == "Relative Abundance (%)"
        ]
        if len(metrics) != 1:
            raise ValueError(
                "Expected one CoverM Relative Abundance (%) column; refuse fuzzy metric selection"
            )
        values[sample] = {}
        saw_unmapped = False
        for row in data:
            name = row["Genome"].removesuffix(".fa")
            value = number(row[metrics[0]], "MAG relative abundance", maximum=100)
            if name == "unmapped":
                if saw_unmapped:
                    raise ValueError("Duplicate unmapped row")
                saw_unmapped = True
                unmapped.append(dict(sample_id=sample, unmapped_percent=value))
                continue
            if name not in mags or name in values[sample]:
                raise ValueError("Unknown/duplicate representative MAG: " + name)
            values[sample][name] = value
        if set(values[sample]) != set(mags):
            raise ValueError("CoverM must report every representative; missing is not zero")
    if set(values) != set(samples):
        raise ValueError("MAG/metadata sample mismatch")
    write(
        output,
        [dict(feature_id=m, **{s: values[s][m] for s in samples}) for m in mags],
        ["feature_id", *samples],
    )
    write(Path(output).with_name("unmapped.tsv"), unmapped, ["sample_id", "unmapped_percent"])


def host_join(evidence, mag_abundance, virus_abundance, taxonomy, function, output):
    matrix, fields = read(mag_abundance, ["feature_id"])
    mags = unique(matrix, "feature_id")
    samples = fields[1:]
    tax = unique(read(taxonomy, ["mag_id", "taxonomy"])[0], "mag_id")
    if set(tax) != set(mags):
        raise ValueError("Taxonomy and abundance MAG IDs must match exactly")
    viruses = {}
    seen = set()
    for row in read(virus_abundance, ["sample_id", "votu", "tpm"])[0]:
        key = (row["sample_id"], row["votu"])
        if row["sample_id"] not in samples or key in seen:
            raise ValueError("Virus/MAG sample mismatch or duplicate abundance")
        seen.add(key)
        viruses[key] = number(row["tpm"], "viral TPM")
    vids = {v for _, v in seen}
    if seen != {(s, v) for s in samples for v in vids}:
        raise ValueError("Virus abundance must be dense")
    functions = {m: set() for m in mags}
    for r in read(function, ["mag_id", "database", "annotation"])[0]:
        if r["mag_id"] not in mags:
            raise ValueError("Function row not in representative MAG set")
        functions[r["mag_id"]].add((r["database"], r["annotation"]))
    joined = []
    unmatched = []
    for r in read(evidence, ["virus_id", "database_mode", "native_prediction"])[0]:
        if r["virus_id"] not in vids:
            raise ValueError("Prediction virus missing from abundance")
        payload = json.loads(r["native_prediction"])
        # iPHoP genus calls cannot be converted into MAG-specific host edges.
        # iPHoP names a custom-database host by its genome file; the extension it keeps depends on
        # how the database was built, so try the name as written before dropping one.
        host = payload.get("Host genome", "")
        if host not in mags:
            for suffix in (".fa", ".fna", ".fasta"):
                if host.endswith(suffix) and host.removesuffix(suffix) in mags:
                    host = host.removesuffix(suffix)
                    break
        if r["database_mode"] != "custom_MAG_genome" or host not in mags:
            unmatched.append(
                dict(
                    virus_id=r["virus_id"],
                    database_mode=r["database_mode"],
                    reason="not_a_project_MAG_genome_call",
                    native_prediction=r["native_prediction"],
                )
            )
            continue
        for sample in samples:
            joined.append(
                dict(
                    virus_id=r["virus_id"],
                    mag_id=host,
                    sample_id=sample,
                    virus_tpm=viruses[sample, r["virus_id"]],
                    mag_relative_percent=number(mags[host][sample], "MAG abundance"),
                    taxonomy=tax[host]["taxonomy"],
                    mag_function_count=len(functions[host]),
                    function_status="annotations_present"
                    if functions[host]
                    else "no_annotations_or_not_assessed",
                    native_prediction=r["native_prediction"],
                    evidence="computational_host_prediction",
                    limitation="not_infection_expression_or_causality;viral_contig_circularity_not_excluded",
                )
            )
    out = Path(output)
    write(
        out / "virus_mag_by_sample.tsv",
        joined,
        [
            "virus_id",
            "mag_id",
            "sample_id",
            "virus_tpm",
            "mag_relative_percent",
            "taxonomy",
            "mag_function_count",
            "function_status",
            "native_prediction",
            "evidence",
            "limitation",
        ],
    )
    write(
        out / "host_predictions_not_MAG_specific.tsv",
        unmatched,
        ["virus_id", "database_mode", "reason", "native_prediction"],
    )
    write(
        out / "mag_function_evidence.tsv",
        [dict(mag_id=m, database=db, annotation=a) for m, fs in functions.items() for db, a in sorted(fs)],
        ["mag_id", "database", "annotation"],
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest="cmd", required=True)
    m = sub.add_parser("matrix")
    m.add_argument("--metadata", required=True)
    m.add_argument("--taxonomy", required=True)
    m.add_argument("--abundance", nargs="+", required=True)
    m.add_argument("--output", required=True)
    j = sub.add_parser("hosts")
    for key in ["evidence", "mag_abundance", "virus_abundance", "taxonomy", "function", "output"]:
        j.add_argument("--" + key.replace("_", "-"), required=True)
    m.add_argument("--provenance", required=True)
    j.add_argument("--provenance", required=True)
    a = p.parse_args()
    if a.cmd == "matrix":
        mag_matrix(a.metadata, a.taxonomy, a.abundance, a.output)
    else:
        host_join(a.evidence, a.mag_abundance, a.virus_abundance, a.taxonomy, a.function, a.output)
        names = [
            "virus_mag_by_sample.tsv",
            "host_predictions_not_MAG_specific.tsv",
            "mag_function_evidence.tsv",
        ]
        write(
            Path(a.output) / "deliverables.tsv",
            [{"table": n, "status": "computed"} for n in names],
            ["table", "status"],
        )
    inputs = (
        [a.metadata, a.taxonomy, *a.abundance]
        if a.cmd == "matrix"
        else [a.evidence, a.mag_abundance, a.virus_abundance, a.taxonomy, a.function]
    )
    destination = Path(a.provenance)
    temporary = destination.parent / ("_" + a.cmd + "_provenance")
    provenance(temporary, inputs, {"action": a.cmd}, __file__)
    (temporary / "provenance.json").replace(destination)
    temporary.rmdir()


if __name__ == "__main__":
    main()
