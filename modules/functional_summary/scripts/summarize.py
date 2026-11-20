#!/usr/bin/env python3
"""Summarize selected native functional searches without carrier inference.

Terms used in the tables (one meaning each):

* DIAMOND panels: a *similarity hit* passed the search filter of ``run_diamond_panel.py`` (best hit
  per protein, E-value, identity and coverage of the module settings; ``search_filter``); a *strict
  hit* is a similarity hit that also meets ``STRICT_RULE`` (identity >= 60%, query and subject
  coverage >= 70%), the original study's subset. Neither is a gene call of the source database.
* HMM profiles: a *similarity hit* passed hmmsearch's default reporting threshold (E-value <= 10); no
  family cut-off was applied, so it is not a family assignment. When the module setting
  ``hmm_gathering_cutoff`` is on, a similarity hit also meets the profile database's own gathering
  cutoff (``--cut_ga``); the search status records which threshold was used (``gathering_cutoff``).
* ResFinder: a blastn row is a similarity hit (E-value <= 1e-5), not a ResFinder gene call.
* RefSeq viral: the single best similarity hit per protein; no strict subset is computed.
"""

import argparse
import csv
import json
import math
from collections import Counter
from pathlib import Path

DIAMOND_COLUMNS = [
    "qseqid",
    "sseqid",
    "pident",
    "length",
    "mismatch",
    "gapopen",
    "qstart",
    "qend",
    "sstart",
    "send",
    "evalue",
    "bitscore",
    "qcovhsp",
    "scovhsp",
    "stitle",
]
DETAIL_FIELDS = [
    "database",
    "protein",
    "subject",
    "pident",
    "alignment_length",
    "evalue",
    "bitscore",
    "qcovhsp",
    "scovhsp",
    "title",
    "strict",
]
NOTE = "protein similarity screen; not expression, infection, transfer, or causality"
STRICT_IDENTITY, STRICT_QUERY_COVER, STRICT_SUBJECT_COVER = 60, 70, 70
STRICT_RULE = f"identity >= {STRICT_IDENTITY}% and qcovhsp >= {STRICT_QUERY_COVER}% and scovhsp >= {STRICT_SUBJECT_COVER}%"
HMM_REPORT_TERM = "similarity_hit (reporting_threshold); not a family assignment"
HMM_GATHERING_REPORT_TERM = (
    "similarity_hit (reporting_threshold); meets the profile's gathering cutoff (--cut_ga)"
)


def hmm_report_term(recorded):
    """The report term of a search: gathering cutoff applied, or reporting threshold only."""
    return HMM_GATHERING_REPORT_TERM if recorded.get("gathering_cutoff") == "applied" else HMM_REPORT_TERM


# tblout fields (0-based) the HMM summary copies, by output column.
TBLOUT_FIELDS = {
    "target": 0,
    "query": 2,
    "query_accession": 3,
    "full_evalue": 4,
    "full_score": 5,
    "best_domain_evalue": 7,
    "best_domain_score": 8,
    "domains_reported": 16,
    "domains_included": 17,
}


def status_row(path, database):
    with open(path, encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        rows = list(reader)
    if (
        len(rows) != 1
        or rows[0].get("database") != database
        or rows[0].get("status") not in ("completed", "no_query_sequences")
    ):
        raise ValueError(f"Missing, inconsistent or unusable search status for {database}")
    return rows[0]


def status(path, database):
    return status_row(path, database)["status"]


def read_hits(path, database):
    # Source summarize_diamond_panel.read_hits, now fails on malformed input.
    rows = []
    with Path(path).open(encoding="utf-8", errors="replace") as handle:
        for number, raw in enumerate(handle, 1):
            if not raw.strip():
                continue
            fields = raw.rstrip("\n").split("\t")
            if len(fields) != 15:
                raise ValueError(f"Malformed DIAMOND row {number} for {database}")
            try:
                pident, qcov, scov = float(fields[2]), float(fields[12]), float(fields[13])
            except ValueError as exc:
                raise ValueError(f"Invalid DIAMOND numeric value in {database} row {number}") from exc
            if not all(math.isfinite(x) for x in (pident, qcov, scov)):
                raise ValueError("Nonfinite DIAMOND percentage")
            rows.append(
                {
                    "database": database,
                    "protein": fields[0],
                    "subject": fields[1],
                    "pident": fields[2],
                    "alignment_length": fields[3],
                    "evalue": fields[10],
                    "bitscore": fields[11],
                    "qcovhsp": fields[12],
                    "scovhsp": fields[13],
                    "title": fields[14],
                    "strict": int(
                        pident >= STRICT_IDENTITY
                        and qcov >= STRICT_QUERY_COVER
                        and scov >= STRICT_SUBJECT_COVER
                    ),
                }
            )
    return rows


def write(path, fields, rows):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def diamond(databases, hits, statuses, detail, summary, manifest, index, evidence=None):
    evidence = evidence or {}
    if (
        not databases
        or len(set(databases)) != len(databases)
        or len(databases) != len(hits)
        or len(hits) != len(statuses)
    ):
        raise ValueError("Each selected DIAMOND database needs one hit file and status")
    detail_rows = []
    summaries = []
    manifests = []
    indexes = []
    for database, hit, status_path in zip(databases, hits, statuses):
        recorded = status_row(status_path, database)
        state = recorded["status"]
        search_filter = recorded.get("search_filter") or "not_recorded"
        rows = read_hits(hit, database)
        if state == "no_query_sequences" and rows:
            raise ValueError("No-query search cannot have hit rows")
        detail_rows.extend(rows)
        counts = {
            "hit_rows": len(rows),
            "unique_proteins": len({row["protein"] for row in rows}),
            "strict_hit_rows": sum(row["strict"] for row in rows),
            "strict_unique_proteins": len({r["protein"] for r in rows if r["strict"]}),
        }
        if state == "no_query_sequences":
            counts = {key: "NA" for key in counts}
        summaries.append(
            {
                "database": database,
                "status": state,
                **counts,
                "evidence_note": NOTE,
                "search_filter": search_filter,
                "strict_rule": STRICT_RULE,
            }
        )
        manifests.append({"database": database, "hit_file": hit, "status_file": status_path, "status": state})
        indexes.append(
            {
                "panel": database,
                "hit_file": hit,
                "status_file": status_path,
                "hit_rows": counts["hit_rows"],
                "state": (
                    "not_evaluated"
                    if state == "no_query_sequences"
                    else "produced_hits"
                    if rows
                    else "produced_zero_hits"
                ),
                "evidence": evidence.get(database, "unspecified"),
                "report_term": "similarity_hit (search_filter); strict_hit (strict_rule)",
            }
        )
    write(detail, DETAIL_FIELDS, detail_rows)
    write(
        summary,
        [
            "database",
            "status",
            "hit_rows",
            "unique_proteins",
            "strict_hit_rows",
            "strict_unique_proteins",
            "evidence_note",
            "search_filter",
            "strict_rule",
        ],
        summaries,
    )
    write(manifest, ["database", "hit_file", "status_file", "status"], manifests)
    write(
        index, ["panel", "hit_file", "status_file", "hit_rows", "state", "evidence", "report_term"], indexes
    )


def hmm(label, hits, status_path, output):
    recorded = status_row(status_path, label)
    state = recorded["status"]
    term = hmm_report_term(recorded)
    rows = []
    with open(hits, encoding="utf-8", errors="replace") as handle:
        for number, line in enumerate(handle, 1):
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.split()
            if len(fields) < 18:
                raise ValueError(f"Malformed HMMER tblout row {number}")
            rows.append(
                {
                    "database": label,
                    **{name: fields[index] for name, index in TBLOUT_FIELDS.items()},
                    "report_term": term,
                }
            )
    if state == "no_query_sequences" and rows:
        raise ValueError("No-query profile search cannot have hit rows")
    write(output, ["database", *TBLOUT_FIELDS, "report_term"], rows)


def hmm_manifest(labels, summaries, statuses, output, evidence=None):
    evidence = evidence or {}
    if (
        not labels
        or len(labels) != len(summaries)
        or len(labels) != len(statuses)
        or len(set(labels)) != len(labels)
    ):
        raise ValueError("Each selected HMM profile needs a unique summary and status")
    rows = []
    for label, summary, stat in zip(labels, summaries, statuses):
        recorded = status_row(stat, label)
        rows.append(
            {
                "profile": label,
                "path": summary,
                "evidence": evidence.get(label, "profile_homology"),
                "status": recorded["status"],
                "reporting_threshold": recorded.get("reporting_threshold") or "not_recorded",
                "family_assignment": recorded.get("family_assignment") or "not_recorded",
                "gathering_cutoff": recorded.get("gathering_cutoff") or "not_recorded",
                "report_term": hmm_report_term(recorded),
            }
        )
    fields = [
        "profile",
        "path",
        "evidence",
        "status",
        "reporting_threshold",
        "family_assignment",
        "gathering_cutoff",
        "report_term",
    ]
    write(output, fields, rows)


def amr(hits, output):
    with open(hits, encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fields = reader.fieldnames or []
        class_key = next((key for key in ("Class", "Subclass") if key in fields), None)
        gene_key = next((key for key in ("Gene symbol", "Element symbol") if key in fields), None)
        if not class_key or not gene_key or len(fields) != len(set(fields)):
            raise ValueError("AMRFinder result lacks an unambiguous class or gene column")
        classes = Counter()
        genes = Counter()
        for row in reader:
            if None in row or row[class_key] is None or row[gene_key] is None:
                raise ValueError("Malformed AMRFinder result")
            classes[row[class_key]] += 1
            genes[row[gene_key]] += 1
    write(
        output,
        ["level", "name", "hit_rows"],
        [{"level": "class", "name": key, "hit_rows": classes[key]} for key in sorted(classes)]
        + [{"level": "gene", "name": key, "hit_rows": genes[key]} for key in sorted(genes)],
    )


def refseq(hits, status_path, database, output):
    recorded = status_row(status_path, "refseq_viral")
    state = recorded["status"]
    rows = read_hits(hits, "refseq_viral")
    if state == "no_query_sequences" and rows:
        raise ValueError("No-query search cannot have hit rows")
    write(
        output,
        ["metric", "value"],
        [
            {"metric": "database_prefix", "value": database},
            {"metric": "format", "value": "DIAMOND .dmnd; DRAM MMseqs compatibility not established"},
            {"metric": "output_columns", "value": ",".join(DIAMOND_COLUMNS)},
            {"metric": "hit_rows", "value": "NA" if state == "no_query_sequences" else len(rows)},
            {"metric": "status", "value": state},
            {"metric": "search_filter", "value": recorded.get("search_filter") or "not_recorded"},
            {"metric": "report_term", "value": "best similarity hit per protein; no strict subset"},
        ],
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest="mode", required=True)
    x = sub.add_parser("diamond")
    for key in ("databases", "hits", "statuses"):
        x.add_argument("--" + key, nargs="+", required=True)
    for key in ("detail", "summary", "manifest", "index"):
        x.add_argument("--" + key, required=True)
    x.add_argument("--evidence", default="{}")
    x = sub.add_parser("hmm")
    for key in ("label", "hits", "status", "output"):
        x.add_argument("--" + key, required=True)
    x = sub.add_parser("hmm-manifest")
    for key in ("labels", "summaries", "statuses"):
        x.add_argument("--" + key, nargs="+", required=True)
    x.add_argument("--output", required=True)
    x.add_argument("--evidence", default="{}")
    x = sub.add_parser("amr")
    for key in ("hits", "output"):
        x.add_argument("--" + key, required=True)
    x = sub.add_parser("refseq")
    for key in ("hits", "status", "database", "output"):
        x.add_argument("--" + key, required=True)
    a = p.parse_args()
    if a.mode == "diamond":
        diamond(
            a.databases, a.hits, a.statuses, a.detail, a.summary, a.manifest, a.index, json.loads(a.evidence)
        )
    elif a.mode == "hmm":
        hmm(a.label, a.hits, a.status, a.output)
    elif a.mode == "hmm-manifest":
        hmm_manifest(a.labels, a.summaries, a.statuses, a.output, json.loads(a.evidence))
    elif a.mode == "amr":
        amr(a.hits, a.output)
    else:
        refseq(a.hits, a.status, a.database, a.output)


if __name__ == "__main__":
    main()
