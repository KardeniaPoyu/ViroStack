"""Sequence-hash union of selected callers; retain caller and sequence provenance."""

from __future__ import annotations
import argparse
from collections import OrderedDict
import csv
import hashlib
from pathlib import Path
from common import fasta, table, write_fasta, status


def selected_dvf(path, min_length, min_score, max_pvalue):
    selected = set()
    with Path(path).open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not {"name", "len", "score", "pvalue"}.issubset(reader.fieldnames or []):
            raise ValueError("DeepVirFinder output lacks name/len/score/pvalue")
        for row in reader:
            if (
                int(float(row["len"])) >= min_length
                and float(row["score"]) >= min_score
                and float(row["pvalue"]) <= max_pvalue
            ):
                selected.add(row["name"].split()[0])
    return selected


def merge(sources):
    records = OrderedDict()
    for tool, path, wanted in sources:
        for identifier, description, sequence in fasta(path):
            if wanted is not None and identifier not in wanted:
                continue
            digest = hashlib.sha256(sequence.encode()).hexdigest()
            row = records.setdefault(
                digest, {"sequence": sequence, "tools": [], "ids": [], "descriptions": []}
            )
            if tool not in row["tools"]:
                row["tools"].append(tool)
            row["ids"].append(f"{tool}:{identifier}")
            row["descriptions"].append(f"{tool}:{description}")
    return records


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--vibrant")
    p.add_argument("--virsorter2")
    p.add_argument("--assembly")
    p.add_argument("--dvf-predictions")
    p.add_argument("--min-length", type=int, default=2000)
    p.add_argument("--min-score", type=float, default=0.7)
    p.add_argument("--max-pvalue", type=float, default=0.05)
    p.add_argument("--output-fasta", required=True)
    p.add_argument("--provenance", required=True)
    p.add_argument("--status", required=True)
    a = p.parse_args()
    sources = []
    if a.vibrant:
        sources.append(("VIBRANT", a.vibrant, None))
    if a.virsorter2:
        sources.append(("VirSorter2", a.virsorter2, None))
    if a.dvf_predictions:
        if not a.assembly:
            p.error("--assembly is required for DeepVirFinder")
        sources.append(
            (
                "DeepVirFinder",
                a.assembly,
                selected_dvf(a.dvf_predictions, a.min_length, a.min_score, a.max_pvalue),
            )
        )
    if not sources:
        p.error("Select at least one caller")
    records = merge(sources)
    seqs, rows = [], []
    for index, (digest, record) in enumerate(records.items(), 1):
        identifier = f"viral_candidate_{index:08d}_{digest[:16]}"
        seqs.append((identifier, record["sequence"]))
        rows.append(
            dict(
                candidate_id=identifier,
                source_tools=",".join(record["tools"]),
                source_ids=";".join(record["ids"]),
                length=len(record["sequence"]),
                sequence_sha256=digest,
                source_descriptions=";".join(record["descriptions"]),
            )
        )
    write_fasta(a.output_fasta, seqs)
    table(
        a.provenance,
        ["candidate_id", "source_tools", "source_ids", "length", "sequence_sha256", "source_descriptions"],
        rows,
    )
    status(
        a.status,
        "succeeded" if rows else "no_candidates",
        candidate_count=len(rows),
        tools=[s[0] for s in sources],
    )


if __name__ == "__main__":
    main()
