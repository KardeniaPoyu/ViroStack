#!/usr/bin/env python3
"""Strict MAG matrix and virus/MAG evidence joins; never infer infection."""

import argparse
import json
import sys
from pathlib import Path
from integration_io import read, unique, number, write, provenance
from mag_function_input import FUNCTION_FIELDS, mag_functions, mag_function_states, function_status

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from lib.states import COMPLETED, EMPTY_CANDIDATES, NO_HITS, write_status  # noqa: E402

# Whether a sample row of a virus-MAG edge has the vOTU (TPM > 0) and the MAG (relative abundance > 0).
DETECTION = {
    (True, True): "both_detected",
    (True, False): "virus_only",
    (False, True): "mag_only",
    (False, False): "neither_detected",
}
# An edge is a genome-level iPHoP prediction (sequence association), not co-detection; a prophage of
# the MAG or a vOTU assembled from the MAG's reads can make the prediction depend on the MAG itself.
LIMITATION = (
    "not_infection_expression_or_causality;viral_contig_circularity_not_excluded;"
    "prophage_or_shared_assembly_dependence_not_assessed;co_detection_is_not_host_support"
)


def mag_matrix(metadata, taxonomy, paths, output):
    samples = list(unique(read(metadata, ["sample_id"])[0], "sample_id"))
    mags = unique(read(taxonomy, ["mag_id", "taxonomy"])[0], "mag_id")
    # Zero representatives is a legal upstream result (QC kept no MAG): every per-sample table is then
    # header-only and the matrix has no rows. A missing file or a sample mismatch is still an error.
    if len(paths) != len(samples):
        raise ValueError(
            "Require one abundance file per metadata sample (and the taxonomy of the representative MAGs)"
        )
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
    return len(mags)


def host_join(
    evidence, mag_abundance, virus_abundance, taxonomy, function, output, function_states=None, *, typed=False
):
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
    functions = mag_functions(function, mags, typed=typed)
    states = mag_function_states(function_states, mags, functions, typed=typed) if function_states else None
    function_counts = {
        mag: {
            "mag_function_count": len({(db, annotation) for db, annotation, _ in entry["pairs"]}),
            "mag_ko_count": len(entry["kos"]),
            "mag_other_annotation_count": len(entry["other"]),
            "function_status": function_status(entry, None if states is None else states[mag]),
        }
        for mag, entry in functions.items()
    }
    joined = []
    unmatched = []
    edges = {}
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
        # One global prediction becomes a row in every sample, detected or not (sample_detection says
        # which); the unique virus-MAG edges are counted apart in virus_mag_edges.tsv (audit V15).
        edge = edges.setdefault(
            (r["virus_id"], host),
            dict(virus_id=r["virus_id"], mag_id=host, taxonomy=tax[host]["taxonomy"], records=0),
        )
        edge["records"] += 1
        for sample in samples:
            virus_tpm = viruses[sample, r["virus_id"]]
            mag_percent = number(mags[host][sample], "MAG abundance")
            joined.append(
                dict(
                    virus_id=r["virus_id"],
                    mag_id=host,
                    sample_id=sample,
                    virus_tpm=virus_tpm,
                    mag_relative_percent=mag_percent,
                    sample_detection=DETECTION[virus_tpm > 0, mag_percent > 0],
                    taxonomy=tax[host]["taxonomy"],
                    **function_counts[host],
                    native_prediction=r["native_prediction"],
                    evidence="computational_host_prediction",
                    limitation=LIMITATION,
                )
            )
    edge_rows = []
    for (virus, host), edge in sorted(edges.items()):
        states = [
            DETECTION[viruses[s, virus] > 0, number(mags[host][s], "MAG abundance") > 0] for s in samples
        ]
        edge_rows.append(
            dict(
                virus_id=virus,
                mag_id=host,
                taxonomy=edge["taxonomy"],
                prediction_records=edge["records"],
                sample_rows=edge["records"] * len(samples),
                samples_virus_detected=sum(state in ("both_detected", "virus_only") for state in states),
                samples_mag_detected=sum(state in ("both_detected", "mag_only") for state in states),
                samples_co_detected=states.count("both_detected"),
                evidence="computational_host_prediction",
                limitation=LIMITATION,
            )
        )
    out = Path(output)
    write(
        out / "virus_mag_edges.tsv",
        edge_rows,
        [
            "virus_id",
            "mag_id",
            "taxonomy",
            "prediction_records",
            "sample_rows",
            "samples_virus_detected",
            "samples_mag_detected",
            "samples_co_detected",
            "evidence",
            "limitation",
        ],
    )
    write(
        out / "virus_mag_by_sample.tsv",
        joined,
        [
            "virus_id",
            "mag_id",
            "sample_id",
            "virus_tpm",
            "mag_relative_percent",
            "sample_detection",
            "taxonomy",
            "mag_function_count",
            "mag_ko_count",
            "mag_other_annotation_count",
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
    evidence_rows = [
        dict(zip(FUNCTION_FIELDS, (m, *pair))) for m, fs in functions.items() for pair in sorted(fs["pairs"])
    ]
    write(out / "mag_function_evidence.tsv", evidence_rows, FUNCTION_FIELDS)
    return {
        "virus_mag_edges.tsv": len(edge_rows),
        "virus_mag_by_sample.tsv": len(joined),
        "host_predictions_not_MAG_specific.tsv": len(unmatched),
        "mag_function_evidence.tsv": len(evidence_rows),
    }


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
    j.add_argument(
        "--function-status",
        help="mag_annotation's mag_function_status.tsv: tells MAGs annotated without a hit from MAGs not annotated",
    )
    j.add_argument(
        "--function-adapter", choices=("legacy", "typed"), help="Validate typed MAG function input"
    )
    j.add_argument("--status", type=Path, help="Write public join status with the table row counts")
    m.add_argument("--provenance", required=True)
    j.add_argument("--provenance", required=True)
    a = p.parse_args()
    state = COMPLETED
    if a.cmd == "matrix":
        if not mag_matrix(a.metadata, a.taxonomy, a.abundance, a.output):
            state = EMPTY_CANDIDATES
    else:
        if not read(a.mag_abundance, ["feature_id"])[0]:
            state = EMPTY_CANDIDATES
        counts = host_join(
            a.evidence,
            a.mag_abundance,
            a.virus_abundance,
            a.taxonomy,
            a.function,
            a.output,
            a.function_status,
            typed=a.function_adapter == "typed",
        )
        write(
            Path(a.output) / "deliverables.tsv",
            [
                {
                    "table": name,
                    # With no representative MAG the tables built from MAGs are empty by construction; the
                    # tool-prediction table without a MAG-specific host is still computed from the evidence.
                    "status": EMPTY_CANDIDATES
                    if state == EMPTY_CANDIDATES and name != "host_predictions_not_MAG_specific.tsv"
                    else "computed",
                    "rows": rows,
                }
                for name, rows in counts.items()
            ],
            ["table", "status", "rows"],
        )
    inputs = (
        [a.metadata, a.taxonomy, *a.abundance]
        if a.cmd == "matrix"
        else [a.evidence, a.mag_abundance, a.virus_abundance, a.taxonomy, a.function]
        + ([a.function_status] if a.function_status else [])
    )
    destination = Path(a.provenance)
    temporary = destination.parent / ("_" + a.cmd + "_provenance")
    # Unchanged "computed" unless there is no representative MAG: then the public state says so.
    provenance(
        temporary,
        inputs,
        {"action": a.cmd},
        __file__,
        status="computed" if state == COMPLETED else state,
    )
    (temporary / "provenance.json").replace(destination)
    temporary.rmdir()
    if a.cmd == "hosts" and a.status:
        if state == COMPLETED and not counts["virus_mag_edges.tsv"]:
            state = NO_HITS
        write_status(a.status, state, rows=counts)


if __name__ == "__main__":
    main()
