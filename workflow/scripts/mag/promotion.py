#!/usr/bin/env python3
"""Combine source candidate provenance, QC decisions and native dRep membership."""

import argparse
import csv
import hashlib
import json
import shutil
from pathlib import Path


def read(path, required):
    with open(path) as h:
        reader = csv.DictReader(h, delimiter="\t")
        if (
            not reader.fieldnames
            or len(reader.fieldnames) != len(set(reader.fieldnames))
            or not set(required) <= set(reader.fieldnames)
        ):
            raise ValueError("Invalid table schema: " + str(path))
        data = list(reader)
        if any(None in r or any(v is None for v in r.values()) for r in data):
            raise ValueError("Ragged table: " + str(path))
        return data


def unique(rows, key):
    result = {}
    for r in rows:
        k = r[key]
        if not k or k in result:
            raise ValueError("Missing or duplicate " + key + ": " + k)
        result[k] = r
    return result


# filter_reason of a dRep_filtered genome in dRep's membership table (operations.drep_filter_reasons):
# dRep's -l, or its -comp/-con judged on the quality dRep recorded; empty for every other status.
FILTER_REASONS = {"length", "completeness", "contamination", "completeness;contamination"}


def write(path, fields, records):
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="") as h:
        w = csv.DictWriter(h, delimiter="\t", fieldnames=fields)
        w.writeheader()
        w.writerows(records)


def promote(
    sources,
    contigs,
    quality,
    membership,
    mapping_out,
    contigs_out,
    provenance_out=None,
    candidate_quality_out=None,
    representative_quality_out=None,
    representative_contigs_out=None,
):
    src = unique(read(sources, ["source_sample", "new_mag_id"]), "new_mag_id")
    q = unique(read(quality, ["mag_id", "selected"]), "mag_id")
    members = unique(
        read(membership, ["candidate_id", "cluster_id", "representative_id", "status", "filter_reason"]),
        "candidate_id",
    )
    if set(src) != set(q):
        raise ValueError("Candidate source and QC IDs differ")
    selected = set()
    for name, row in q.items():
        value = row["selected"].lower()
        if value not in {"true", "false", "1", "0"}:
            raise ValueError("Invalid quality selection")
        if value in {"true", "1"}:
            selected.add(name)
    if set(members) != selected:
        raise ValueError("dRep membership and selected QC IDs differ")
    result = []
    for name in sorted(src):
        binding = src[name].get("source_assembly_binding", "not_verified")
        if binding not in {"not_verified", "sequence_membership_verified"}:
            raise ValueError("Invalid candidate assembly binding for " + name)
        if name not in selected:
            status = "QC_rejected"
            cluster = ""
            rep = ""
            reason = ""
        else:
            record = members[name]
            cluster = record["cluster_id"]
            rep = record["representative_id"]
            # Why dRep's own filter removed the genome, as operations.drep_filter_reasons names it.
            reason = record["filter_reason"]
            status = {
                "member": "redundant",
                "representative": "representative",
                "dRep_filtered": "dRep_filtered",
            }.get(record["status"])
            if (
                status is None
                or (status == "dRep_filtered" and (cluster or rep))
                or (status != "dRep_filtered" and (not cluster or not rep))
                or (status == "dRep_filtered" and reason not in FILTER_REASONS)
                or (status != "dRep_filtered" and reason)
            ):
                raise ValueError("Invalid dRep membership for " + name)
            if status != "dRep_filtered":
                if (status == "representative") != (name == rep):
                    raise ValueError("Invalid representative identity for " + name)
                winner = members.get(rep)
                if (
                    winner is None
                    or winner["status"] != "representative"
                    or winner["cluster_id"] != cluster
                    or winner["representative_id"] != rep
                ):
                    raise ValueError("Missing or inconsistent dRep representative for " + name)
        result.append(
            {
                "candidate_mag_id": name,
                "source_sample": src[name]["source_sample"],
                "source_assembly_binding": binding,
                "secondary_cluster": cluster,
                "representative_mag_id": rep,
                "status": status,
                "filter_reason": reason,
            }
        )
    contig_rows = read(contigs, ["contig_id", "mag_id", "dastool_bin", "source_sample"])
    seen = set()
    for row in contig_rows:
        if (
            row["mag_id"] not in src
            or row["source_sample"] != src[row["mag_id"]]["source_sample"]
            or row["contig_id"] in seen
        ):
            raise ValueError("Contig source mapping mismatch")
        binding = row.get("source_assembly_binding", "not_verified")
        if binding != src[row["mag_id"]].get("source_assembly_binding", "not_verified"):
            raise ValueError("Contig assembly binding mismatch")
        row["source_assembly_binding"] = binding
        seen.add(row["contig_id"])
    if {r["mag_id"] for r in contig_rows} != set(src):
        raise ValueError("Contig mapping does not cover candidates")
    write(
        mapping_out,
        [
            "candidate_mag_id",
            "source_sample",
            "source_assembly_binding",
            "secondary_cluster",
            "representative_mag_id",
            "status",
            "filter_reason",
        ],
        result,
    )
    write(
        contigs_out,
        ["contig_id", "mag_id", "dastool_bin", "source_sample", "source_assembly_binding"],
        contig_rows,
    )
    views = (candidate_quality_out, representative_quality_out, representative_contigs_out)
    if any(views):
        if not all(views):
            raise ValueError("All representative delivery paths are required")
        # Preserve the native candidate quality table; the representative view
        # follows the source deliver method and retains its row order and schema.
        shutil.copyfile(quality, candidate_quality_out)
        with open(quality) as handle:
            quality_fields = next(csv.reader(handle, delimiter="\t"))
        by_candidate = {r["candidate_mag_id"]: r for r in result}
        write(
            representative_quality_out,
            quality_fields,
            [row for name, row in q.items() if by_candidate[name]["status"] == "representative"],
        )
        representative_contigs = []
        for row in contig_rows:
            candidate = row["mag_id"]
            mapping = by_candidate[candidate]
            if mapping["status"] == "representative":
                representative_contigs.append(
                    {
                        "contig_id": row["contig_id"],
                        "mag_id": mapping["representative_mag_id"],
                        "dastool_bin": row["dastool_bin"],
                        "candidate_mag_id": candidate,
                        "source_sample": mapping["source_sample"],
                        "source_assembly_binding": mapping["source_assembly_binding"],
                    }
                )
        write(
            representative_contigs_out,
            [
                "contig_id",
                "mag_id",
                "dastool_bin",
                "candidate_mag_id",
                "source_sample",
                "source_assembly_binding",
            ],
            representative_contigs,
        )
    if provenance_out:

        def digest(path):
            h = hashlib.sha256()
            with open(path, "rb") as handle:
                for chunk in iter(lambda: handle.read(4 * 1024 * 1024), b""):
                    h.update(chunk)
            return h.hexdigest()

        Path(provenance_out).write_text(
            json.dumps(
                {
                    "inputs": [
                        {"path": str(Path(p).resolve()), "sha256": digest(p)}
                        for p in (sources, contigs, quality, membership)
                    ],
                    "script_sha256": digest(__file__),
                },
                indent=2,
            )
            + "\n"
        )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    for arg in (
        "sources",
        "contigs",
        "quality",
        "membership",
        "mapping-out",
        "contigs-out",
        "provenance-out",
        "candidate-quality-out",
        "representative-quality-out",
        "representative-contigs-out",
    ):
        p.add_argument("--" + arg, required=True)
    a = p.parse_args()
    promote(
        a.sources,
        a.contigs,
        a.quality,
        a.membership,
        a.mapping_out,
        a.contigs_out,
        a.provenance_out,
        a.candidate_quality_out,
        a.representative_quality_out,
        a.representative_contigs_out,
    )
