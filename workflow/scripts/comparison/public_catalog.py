#!/usr/bin/env python3
"""Versioned public-catalog comparison using ALL HSPs, not a best-hit shortcut.

Pair identity is alignment-length weighted; coverage is union of coordinates.
Overlapping HSPs are audited and pairs with overlaps are not eligible for the
species-like threshold (no unsupported local reconstruction of ANI). Does not
infer genus/family or call unmatched sequences new viruses.
"""

from __future__ import annotations
import argparse
import json
import subprocess
import sys
from collections import defaultdict
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from comparison_io import read, write, number, fasta, digest, provenance

FIELDS = [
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
    "qlen",
    "slen",
]


def union_length(intervals):
    merged = []
    for start, end in sorted(intervals):
        if merged and start <= merged[-1][1] + 1:
            merged[-1][1] = max(end, merged[-1][1])
        else:
            merged.append([start, end])
    return sum(b - a + 1 for a, b in merged)


def pairs(path, queries, refs, evalue):
    grouped = defaultdict(list)
    with Path(path).open() as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            values = line.rstrip().split("\t")
            if values == FIELDS:
                continue
            if len(values) != 14:
                raise ValueError("BLAST must use the declared 14-column format")
            row = dict(zip(FIELDS, values))
            q = row["qseqid"]
            s = row["sseqid"]
            if q not in queries or s not in refs:
                raise ValueError("BLAST ID absent from query/reference FASTA")
            if number(row["qlen"], "qlen", 1) != len(queries[q]) or number(row["slen"], "slen", 1) != len(
                refs[s]
            ):
                raise ValueError("BLAST sequence length mismatch")
            if number(row["evalue"], "evalue") > evalue:
                continue
            for key in ("qstart", "qend", "sstart", "send", "length"):
                val = number(row[key], key, 1)
                if int(val) != val:
                    raise ValueError("nonintegral alignment coordinates")
                row[key] = int(val)
            if max(row["qstart"], row["qend"]) > len(queries[q]) or max(row["sstart"], row["send"]) > len(
                refs[s]
            ):
                raise ValueError("out of bounds HSP")
            row["pident"] = number(row["pident"], "pident", 0, 100)
            grouped[q, s].append(row)
    out = []
    for (q, s), rows in sorted(grouped.items()):
        # Exact duplicate HSPs do not provide independent evidence.
        unique = {
            tuple(r[k] for k in ("qstart", "qend", "sstart", "send", "length", "pident")): r for r in rows
        }
        hsps = list(unique.values())
        qi = [sorted((r["qstart"], r["qend"])) for r in hsps]
        si = [sorted((r["sstart"], r["send"])) for r in hsps]
        qlen = union_length(qi)
        slen = union_length(si)
        overlap = qlen < sum(b - a + 1 for a, b in qi) or slen < sum(b - a + 1 for a, b in si)
        identity = sum(r["pident"] * r["length"] for r in hsps) / sum(r["length"] for r in hsps)
        qc = 100 * qlen / len(queries[q])
        sc = 100 * slen / len(refs[s])
        out.append(
            dict(
                votu=q,
                reference=s,
                hsp_count=len(hsps),
                identity_percent=identity,
                query_coverage_percent=qc,
                reference_coverage_percent=sc,
                shorter_coverage_percent=qc if len(queries[q]) <= len(refs[s]) else sc,
                overlap="yes" if overlap else "no",
            )
        )
    return out


def compare(a):
    queries = fasta(a.query)
    rows, _ = read(
        a.catalogs,
        [
            "catalog",
            "version",
            "reference_fasta",
            "blast",
            "query_sha256",
            "reference_sha256",
            "search_evalue",
            "search_status",
        ],
    )
    seen = set()
    audits = []
    out = []
    matches = defaultdict(set)
    all_states = {}
    inputs = [a.query, a.catalogs]
    for r in rows:
        cat = r["catalog"]
        if not cat or cat in seen or not r["version"]:
            raise ValueError("catalog ID/version missing or duplicated")
        seen.add(cat)
        base = a.catalogs.resolve().parent
        ref = (base / r["reference_fasta"]).resolve()
        blast = (base / r["blast"]).resolve()
        if (
            r["search_status"] not in ("completed", "empty_candidates", "no_candidates")
            or (r["search_status"] in ("empty_candidates", "no_candidates")) != (not queries)
            or digest(a.query) != r["query_sha256"]
            or digest(ref) != r["reference_sha256"]
        ):
            raise ValueError("search receipt/hash mismatch")
        # A search at E-value S holds every hit with E <= S, so it serves a summary at a.evalue
        # exactly when S >= a.evalue (pairs() then drops the hits above a.evalue).
        search_evalue = number(r["search_evalue"], "search_evalue", 0)
        if search_evalue < a.evalue:
            raise ValueError(
                f"search E-value {search_evalue:g} of catalog {cat} is more restrictive than the summary "
                f"E-value {a.evalue:g}: the stored search lacks hits the summary needs; search again"
            )
        ps = pairs(blast, queries, fasta(ref), a.evalue)
        inputs.extend([ref, blast])
        perq = defaultdict(list)
        for p in ps:
            p.update(catalog=cat, version=r["version"])
            p["eligible"] = (
                "yes"
                if p["overlap"] == "no"
                and p["identity_percent"] >= a.identity
                and p["shorter_coverage_percent"] >= a.coverage
                else "no"
            )
            perq[p["votu"]].append(p)
            audits.append(p)
        for q in queries:
            hits = perq[q]
            eligible = [p for p in hits if p["eligible"] == "yes"]
            state = (
                "known_species_like_under_threshold"
                if eligible
                else "related_below_threshold_or_overlap_review"
                if hits
                else "no_public_match_under_search_threshold"
            )
            if eligible:
                matches[q].add(cat)
            all_states[q, cat] = state
            out.append(
                dict(
                    votu=q,
                    catalog=cat,
                    version=r["version"],
                    status=state,
                    matching_references=";".join(sorted(p["reference"] for p in eligible)),
                )
            )
    write(
        a.outdir / "public_catalog_pair_audit.tsv",
        audits,
        [
            "votu",
            "reference",
            "catalog",
            "version",
            "hsp_count",
            "identity_percent",
            "query_coverage_percent",
            "reference_coverage_percent",
            "shorter_coverage_percent",
            "overlap",
            "eligible",
        ],
    )
    write(
        a.outdir / "public_catalog_overlap.tsv",
        out,
        ["votu", "catalog", "version", "status", "matching_references"],
    )
    write(
        a.outdir / "novelty_by_votu.tsv",
        [
            dict(
                votu=q,
                matched_catalogs=";".join(sorted(matches[q])),
                status="known_species_like_under_threshold"
                if matches[q]
                else "no_qualifying_public_match_or_review"
                if rows
                else "not_declared",
                interpretation="database/version/threshold specific; not evidence of a novel virus",
            )
            for q in queries
        ],
        ["votu", "matched_catalogs", "status", "interpretation"],
    )
    provenance(
        a.outdir,
        inputs,
        {
            "identity_percent": a.identity,
            "shorter_coverage_percent": a.coverage,
            "evalue": a.evalue,
            "catalog_versions": {r["catalog"]: r["version"] for r in rows},
            "overlap_policy": "review; no species-like assignment",
            "ANI_method": "nonoverlapping all-HSP alignment-weighted identity",
        },
        __file__,
        # An empty viral catalog has nothing to compare: the tables are header-only.
        status="computed" if queries else "no_candidates",
    )


def search(a):
    # Index under this versioned output, never modify the external reference.
    queries = fasta(a.query)
    fasta(a.reference)
    if not a.version or a.threads < 1:
        raise ValueError("version/threads required")
    a.outdir.mkdir(parents=True, exist_ok=True)
    blast = a.outdir / "all_hsps.tsv"
    if not queries:
        # An empty viral catalog: BLAST is not run; the receipt says so and the HSP table is empty.
        blast.write_text("")
        write_receipt(a, blast, "no_candidates")
        provenance(a.outdir, [a.query, a.reference], {"argv": []}, __file__, status="no_candidates")
        return
    db = a.outdir / "reference_db"
    subprocess.run(
        ["makeblastdb", "-in", str(a.reference.resolve()), "-dbtype", "nucl", "-out", str(db.resolve())],
        check=True,
    )
    # -max_hsps is left unset: BLAST+ accepts only values >= 1 for it, and without it blastn keeps
    # every HSP of a query/subject pair, which the all-HSP comparison needs.
    cmd = [
        a.executable,
        "-query",
        str(a.query.resolve()),
        "-db",
        str(db.resolve()),
        "-num_threads",
        str(a.threads),
        "-evalue",
        str(a.evalue),
        "-outfmt",
        "6 " + " ".join(FIELDS),
        "-out",
        str(blast.resolve()),
        "-max_target_seqs",
        str(max(1, len(fasta(a.reference)))),
    ]
    version = subprocess.run([a.executable, "-version"], capture_output=True, text=True, check=True).stdout
    with (a.outdir / "blast.log").open("w") as log:
        subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT, check=True)
    # Receipt published only after exit 0 and syntactically valid result.
    pairs(blast, fasta(a.query), fasta(a.reference), a.evalue)
    write_receipt(a, blast, "completed")
    provenance(a.outdir, [a.query, a.reference], {"argv": cmd}, __file__, software={"blastn": version})


def write_receipt(a, blast, search_status):
    write(
        a.outdir / "catalog.tsv",
        [
            dict(
                catalog=a.catalog,
                version=a.version,
                reference_fasta=str(a.reference.resolve()),
                blast=str(blast.resolve()),
                query_sha256=digest(a.query),
                reference_sha256=digest(a.reference),
                search_evalue=a.evalue,
                search_status=search_status,
            )
        ],
        [
            "catalog",
            "version",
            "reference_fasta",
            "blast",
            "query_sha256",
            "reference_sha256",
            "search_evalue",
            "search_status",
        ],
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest="command", required=True)
    for name in ("search", "compare"):
        sp = sub.add_parser(name)
        sp.add_argument("--query", type=Path, required=True)
        sp.add_argument("--outdir", type=Path, required=True)
        sp.add_argument("--evalue", type=float, default=1e-5)
        if name == "compare":
            sp.add_argument("--catalogs", type=Path, required=True)
            sp.add_argument("--identity", type=float, default=95)
            sp.add_argument("--coverage", type=float, default=85)
        else:
            sp.add_argument("--reference", type=Path, required=True)
            sp.add_argument("--catalog", required=True)
            sp.add_argument("--version", required=True)
            sp.add_argument("--executable", default="blastn")
            sp.add_argument("--threads", type=int, default=4)
    a = p.parse_args()
    number(a.evalue, "evalue", 0)
    if a.command == "compare":
        number(a.identity, "identity", 0, 100)
        number(a.coverage, "coverage", 0, 100)
        compare(a)
    else:
        search(a)


if __name__ == "__main__":
    main()
