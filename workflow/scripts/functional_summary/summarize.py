#!/usr/bin/env python3
"""Summarize selected native functional searches without carrier inference."""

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


def status(path, database):
    with open(path, encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        rows = list(reader)
    if (
        len(rows) != 1
        or rows[0].get("database") != database
        or rows[0].get("status") not in ("completed", "no_query_sequences")
    ):
        raise ValueError(f"Missing, inconsistent or unusable search status for {database}")
    return rows[0]["status"]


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
                    "strict": int(pident >= 60 and qcov >= 70 and scov >= 70),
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
        state = status(status_path, database)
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
        summaries.append({"database": database, "status": state, **counts, "evidence_note": NOTE})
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
        ],
        summaries,
    )
    write(manifest, ["database", "hit_file", "status_file", "status"], manifests)
    write(index, ["panel", "hit_file", "status_file", "hit_rows", "state", "evidence"], indexes)


def hmm(label, hits, status_path, output):
    state = status(status_path, label)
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
                    "target": fields[0],
                    "query": fields[2],
                    "full_evalue": fields[4],
                    "full_score": fields[5],
                    "best_domain_evalue": fields[7],
                    "best_domain_score": fields[8],
                }
            )
    if state == "no_query_sequences" and rows:
        raise ValueError("No-query profile search cannot have hit rows")
    write(
        output,
        [
            "database",
            "target",
            "query",
            "full_evalue",
            "full_score",
            "best_domain_evalue",
            "best_domain_score",
        ],
        rows,
    )


def hmm_manifest(labels, summaries, statuses, output, evidence=None):
    evidence = evidence or {}
    if (
        not labels
        or len(labels) != len(summaries)
        or len(labels) != len(statuses)
        or len(set(labels)) != len(labels)
    ):
        raise ValueError("Each selected HMM profile needs a unique summary and status")
    write(
        output,
        ["profile", "path", "evidence", "status"],
        [
            {
                "profile": label,
                "path": summary,
                "evidence": evidence.get(label, "profile_homology"),
                "status": status(stat, label),
            }
            for label, summary, stat in zip(labels, summaries, statuses)
        ],
    )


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
    state = status(status_path, "refseq_viral")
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
