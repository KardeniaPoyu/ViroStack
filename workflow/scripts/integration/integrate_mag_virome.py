#!/usr/bin/env python3
"""Strict MAG matrix and virus/MAG evidence joins; never infer infection."""

import argparse
import json
import re
from pathlib import Path
from integration_io import read, unique, number, write, provenance, text

# Public result states (workflow/scripts/lib/states.py); written as words so this script's helper set is unchanged.
COMPLETED = "completed"
EMPTY_CANDIDATES = "empty_candidates"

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
# mag_annotation's mag_function.tsv types each row (audit V11): a KO is a `KEGG_KO` row (eggNOG-mapper's
# KEGG_ko column or a KOfam hit above its profile threshold); an eggNOG seed ortholog of a hit without a KO
# (`eggNOG_seed_ortholog`) and a panel subject (`subject_id`) are other annotations, never KOs.
KO_TYPE = "KEGG_KO"
KO = re.compile(r"K\d{5}")
# States of mag_function_status.tsv (workflow/scripts/integration/mag_deliver.py).
HIT_STATES = {"seed_ortholog_only", "ko_evidence", "similarity_hit"}
STATUS_STATES = HIT_STATES | {"not_run", "run_no_hit"}
FUNCTION_FIELDS = ["mag_id", "database", "annotation", "annotation_type"]


def mag_functions(function, mags):
    """MAG -> {kos, other, pairs}: distinct KO IDs, other (database, annotation) pairs, every typed row."""
    rows, fields = read(function, ["mag_id", "database", "annotation"])
    if "annotation_type" not in fields:
        raise ValueError(
            f"{function} has no annotation_type column: a MAG function table written before audit V11 "
            "holds eggNOG seed orthologs in `annotation`, which cannot be told from KOs; rerun "
            "mag_annotation (mag_function_long) or supply a table with annotation_type"
        )
    functions = {m: {"kos": set(), "other": set(), "pairs": set()} for m in mags}
    for r in rows:
        if r["mag_id"] not in mags:
            raise ValueError("Function row not in representative MAG set")
        kind = text(r["annotation_type"])
        if not kind:
            raise ValueError(f"Function row without annotation_type: {r['mag_id']} {r['annotation']}")
        entry = functions[r["mag_id"]]
        if kind == KO_TYPE:
            if not KO.fullmatch(r["annotation"]):
                raise ValueError(f"KEGG_KO row with a non-KO annotation: {r['annotation']!r}")
            entry["kos"].add(r["annotation"])
        else:
            entry["other"].add((r["database"], r["annotation"]))
        entry["pairs"].add((r["database"], r["annotation"], kind))
    return functions


def mag_function_states(path, mags, functions):
    """MAG -> the states of mag_function_status.tsv, checked against the function table."""
    states = {m: {} for m in mags}
    for r in read(path, ["mag_id", "database", "state"])[0]:
        if r["mag_id"] not in mags:
            raise ValueError("Function status row not in representative MAG set: " + r["mag_id"])
        if r["state"] not in STATUS_STATES or r["database"] in states[r["mag_id"]]:
            raise ValueError(f"Invalid or duplicate function status: {r['mag_id']} {r['database']}")
        states[r["mag_id"]][r["database"]] = r["state"]
    for mag, by_database in states.items():
        if not by_database:
            raise ValueError("mag_function_status.tsv has no row for MAG " + mag)
        found = set(by_database.values())
        if bool(functions[mag]["kos"]) != ("ko_evidence" in found) or bool(functions[mag]["pairs"]) != bool(
            found & HIT_STATES
        ):
            raise ValueError(f"mag_function.tsv and mag_function_status.tsv disagree for MAG {mag}")
    return states


def function_status(entry, states):
    """KO evidence, seed ortholog or similarity only, or no annotation (run without a hit / not run)."""
    if entry["kos"]:
        return "ko_evidence"
    if entry["other"]:
        return "seed_ortholog_or_similarity_only"
    if states is None:
        return "no_annotations_or_not_assessed"
    return "run_no_hit" if set(states.values()) - {"not_run"} else "not_run"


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


def host_join(evidence, mag_abundance, virus_abundance, taxonomy, function, output, function_states=None):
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
    functions = mag_functions(function, mags)
    states = mag_function_states(function_states, mags, functions) if function_states else None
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
                    mag_function_count=len({(db, a) for db, a, _ in functions[host]["pairs"]}),
                    mag_ko_count=len(functions[host]["kos"]),
                    mag_other_annotation_count=len(functions[host]["other"]),
                    function_status=function_status(
                        functions[host], None if states is None else states[host]
                    ),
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


if __name__ == "__main__":
    main()
