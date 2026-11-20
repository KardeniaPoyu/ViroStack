#!/usr/bin/env python3
"""Source MAG delivery blocks with explicit selected input files."""

import argparse
import csv
import hashlib
import json
import re
from collections import Counter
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


# Function tables over an explicit MAG set (audit V11). operations.orfs predicts proteins only for
# the representatives labelled hq_marker_candidate and names that set in orf_status.tsv (`mag_set`)
# and per representative in orf_mag_set.tsv; abundance covers every representative.
KO = re.compile(r"K\d{5}")
# eggNOG-mapper 2.1 annotation columns, read by name from its `#query` header line.
EGGNOG_COLUMNS = ("query", "seed_ortholog", "KEGG_ko")
KO_TOOLS = ("eggNOG", "KOfam")
FUNCTION_FIELDS = [
    "mag_id",
    "protein_id",
    "database",
    "annotation",
    "annotation_type",
    "native_scores",
    "evidence",
    "mag_set",
]
STATUS_FIELDS = [
    "mag_id",
    "database",
    "mag_set",
    "in_mag_set",
    "state",
    "not_run_reason",
    "proteins",
    "proteins_with_hit",
    "proteins_with_ko",
    "proteins_seed_ortholog_only",
    "ko_count",
]
STATES = ("not_run", "run_no_hit", "seed_ortholog_only", "ko_evidence", "similarity_hit")
SUMMARY_FIELDS = [
    "database",
    "enabled",
    "mag_set",
    "representatives",
    "mags_in_set",
    *STATES,
    "fraction_with_hit",
    "fraction_with_ko",
]


def kegg_kos(value, protein):
    """KOs of eggNOG-mapper's KEGG_ko field (`ko:K00001,ko:K00002`, or `-` for none)."""
    kos = []
    for item in value.split(","):
        item = item.strip()
        if item in ("", "-"):
            continue
        ko = item.removeprefix("ko:")
        if not KO.fullmatch(ko):
            raise ValueError(f"Unexpected eggNOG KEGG_ko entry {item!r} for {protein}")
        if ko not in kos:
            kos.append(ko)
    return kos


def eggnog_hits(path):
    """eggNOG-mapper annotations by query, read by the column names of its `#query` header.

    Returns (header seen, {query: row}). `##` lines are emapper's comments; another `#` line is the
    note the workflow writes when there were no proteins to annotate.
    """
    header, hits = None, {}
    with open(path) as handle:
        for line in handle:
            line = line.rstrip("\n")
            if not line.strip() or line.startswith("##"):
                continue
            if line.startswith("#query"):
                header = line[1:].split("\t")
                missing = [name for name in EGGNOG_COLUMNS if name not in header]
                if missing:
                    raise ValueError(
                        f"eggNOG annotations lack column(s) {', '.join(missing)} "
                        f"(eggNOG-mapper 2.1 format expected): {path}"
                    )
                continue
            if line.startswith("#"):
                continue
            if header is None:
                raise ValueError(f"eggNOG annotation row before the #query header: {path}")
            values = line.split("\t")
            if len(values) != len(header):
                raise ValueError("Invalid eggNOG annotation row (column count differs from the header)")
            row = dict(zip(header, values))
            if row["query"] in hits:
                raise ValueError("Duplicate eggNOG query: " + row["query"])
            hits[row["query"]] = row
    return header is not None, hits


def annotated_set(mapping, mag_set, orf_status):
    """Proteins by MAG, every representative with its set membership, and the set's name.

    The three outputs of operations.orfs are checked against each other.
    """
    proteins = {}
    for row in read(mapping, ["protein_id", "mag_id"])[0]:
        if row["protein_id"] in proteins:
            raise ValueError("Duplicate protein ID")
        proteins[row["protein_id"]] = row["mag_id"]
    status = read(orf_status, ["status", "proteins", "mag_set", "mags_in_set", "representatives"])[0]
    if len(status) != 1 or not status[0]["mag_set"]:
        raise ValueError("orf_status.tsv must have one row naming the annotated MAG set")
    status = status[0]
    members = {}
    for row in read(mag_set, ["mag_id", "annotated", "proteins"])[0]:
        if not row["mag_id"] or row["mag_id"] in members or row["annotated"] not in ("true", "false"):
            raise ValueError("Invalid or duplicate MAG in orf_mag_set.tsv: " + row["mag_id"])
        members[row["mag_id"]] = (row["annotated"] == "true", int(row["proteins"]))
    counts = Counter(proteins.values())
    for mag, (annotated, n) in members.items():
        if counts.get(mag, 0) != n or (n and not annotated):
            raise ValueError(f"orf_mag_set.tsv and protein_to_mag.tsv disagree for {mag}")
    if set(counts) - set(members):
        raise ValueError("protein_to_mag.tsv names a MAG outside orf_mag_set.tsv")
    if (
        int(status["representatives"]) != len(members)
        or int(status["mags_in_set"]) != sum(a for a, _ in members.values())
        or int(status["proteins"]) != len(proteins)
    ):
        raise ValueError("orf_status.tsv does not count the MAGs and proteins of orf_mag_set.tsv")
    return proteins, members, status["mag_set"]


def state_of(database, hit, with_ko):
    if with_ko:
        return "ko_evidence"
    if not hit:
        return "run_no_hit"
    return "seed_ortholog_only" if database == "eggNOG" else "similarity_hit"


def functions(mapping, sources, output, mag_set, orf_status, status_output, summary_output):
    """MAG function long table, each MAG's state per database, and proportions over the annotated set.

    KOs come from eggNOG-mapper's KEGG_ko field and from KOfam hits above the profile threshold. An
    eggNOG hit without a KEGG_ko is kept as its seed ortholog, typed `eggNOG_seed_ortholog`; it is
    never a KO. A database that was not selected, a MAG outside the set and a MAG without predicted
    proteins are `not_run`, apart from `run_no_hit`.
    """
    proteins, members, set_name = annotated_set(mapping, mag_set, orf_status)

    def mag_of(protein, database):
        if protein not in proteins:
            raise ValueError(f"{database} annotates a protein not in protein_to_mag.tsv: {protein}")
        return proteins[protein]

    results = []
    # database -> MAG -> (proteins with a hit, proteins with a KO, distinct KOs); only databases that ran
    evidence = {}

    def record(database, mag, protein, kos=()):
        hit, with_ko, ko_ids = evidence[database].setdefault(mag, (set(), set(), set()))
        hit.add(protein)
        if kos:
            with_ko.add(protein)
            ko_ids.update(kos)

    panels = sources.get("panels", {})
    for panel, path in panels.items():
        evidence[panel] = {}
        with open(path) as handle:
            for r in csv.reader(handle, delimiter="\t"):
                if len(r) < 2:
                    raise ValueError("Invalid panel hit")
                mag = mag_of(r[0], panel)
                record(panel, mag, r[0])
                results.append(
                    [mag, r[0], panel, r[1], "subject_id", json.dumps(r[2:]), "protein_similarity", set_name]
                )
    if sources.get("eggnog"):
        evidence["eggNOG"] = {}
        header_seen, hits = eggnog_hits(sources["eggnog"])
        if proteins and not header_seen:
            raise ValueError("eggNOG annotations have no #query header although proteins were annotated")
        for protein, row in hits.items():
            mag = mag_of(protein, "eggNOG")
            kos = kegg_kos(row["KEGG_ko"], protein)
            record("eggNOG", mag, protein, kos)
            native = json.dumps({k: v for k, v in row.items() if k != "query"})
            if kos:
                results.extend(
                    [mag, protein, "eggNOG", ko, "KEGG_KO", native, "orthology_annotation", set_name]
                    for ko in kos
                )
            else:
                seed = row["seed_ortholog"]
                results.append(
                    [
                        mag,
                        protein,
                        "eggNOG",
                        seed,
                        "eggNOG_seed_ortholog",
                        native,
                        "seed_ortholog_only",
                        set_name,
                    ]
                )
    if sources.get("kofam"):
        evidence["KOfam"] = {}
        with open(sources["kofam"]) as handle:
            for line in handle:
                if not line.startswith("*"):
                    continue
                r = line.rstrip().split("\t")
                if len(r) < 6 or not KO.fullmatch(r[2]):
                    raise ValueError("Unexpected KOfam detail-tsv schema")
                mag = mag_of(r[1], "KOfam")
                record("KOfam", mag, r[1], [r[2]])
                results.append(
                    [
                        mag,
                        r[1],
                        "KOfam",
                        r[2],
                        "KEGG_KO",
                        json.dumps(r[3:]),
                        "above_profile_threshold",
                        set_name,
                    ]
                )
    write(output, [dict(zip(FUNCTION_FIELDS, r)) for r in results], FUNCTION_FIELDS)

    databases = [*KO_TOOLS, *panels]
    status_rows = []
    for mag, (annotated, n) in members.items():
        for database in databases:
            row = dict(
                mag_id=mag,
                database=database,
                mag_set=set_name,
                in_mag_set=str(annotated).lower(),
                state="not_run",
                not_run_reason="",
                proteins=n,
                proteins_with_hit="NA",
                proteins_with_ko="NA",
                proteins_seed_ortholog_only="NA",
                ko_count="NA",
            )
            if not annotated:
                row["not_run_reason"] = "outside_annotated_set"
            elif database not in evidence:
                row["not_run_reason"] = "tool_not_enabled"
            elif not n:
                row["not_run_reason"] = "no_predicted_proteins"
            else:
                hit, with_ko, ko_ids = evidence[database].get(mag, (set(), set(), set()))
                row["state"] = state_of(database, hit, with_ko)
                row["proteins_with_hit"] = len(hit)
                if database in KO_TOOLS:
                    row["proteins_with_ko"] = len(with_ko)
                    row["ko_count"] = len(ko_ids)
                if database == "eggNOG":
                    row["proteins_seed_ortholog_only"] = len(hit - with_ko)
            status_rows.append(row)
    write(status_output, status_rows, STATUS_FIELDS)

    in_set = sum(annotated for annotated, _ in members.values())
    summary = []
    for database in databases:
        states = Counter(
            r["state"] for r in status_rows if r["database"] == database and r["in_mag_set"] == "true"
        )
        enabled = database in evidence
        with_hit = states["ko_evidence"] + states["seed_ortholog_only"] + states["similarity_hit"]

        def fraction(count, applies=True):
            return round(count / in_set, 6) if enabled and applies and in_set else "NA"

        summary.append(
            dict(
                database=database,
                enabled=str(enabled).lower(),
                mag_set=set_name,
                representatives=len(members),
                mags_in_set=in_set,
                **{state: states[state] for state in STATES},
                fraction_with_hit=fraction(with_hit),
                fraction_with_ko=fraction(states["ko_evidence"], database in KO_TOOLS),
            )
        )
    write(summary_output, summary, SUMMARY_FIELDS)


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
    p.add_argument("--status-output", help="functions: state of each MAG per database")
    p.add_argument("--summary-output", help="functions: state counts and proportions per database")
    a = p.parse_args()
    d = json.loads(a.inputs)
    if a.action == "abundance":
        abundance(d["paths"], a.output)
    elif a.action == "functions":
        if not (a.status_output and a.summary_output):
            p.error("functions needs --status-output and --summary-output")
        functions(
            d["mapping"],
            d["sources"],
            a.output,
            d["mag_set"],
            d["orf_status"],
            a.status_output,
            a.summary_output,
        )
    else:
        hosts(d["records"], a.output)
    if a.action == "abundance":
        files = d["paths"]
    elif a.action == "functions":
        files = [
            d["mapping"],
            d["mag_set"],
            d["orf_status"],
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
