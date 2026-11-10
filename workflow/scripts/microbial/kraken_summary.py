#!/usr/bin/env python3
"""Merge Kraken2 reports and build a single-rank clade-read taxonomy table."""

import argparse
from pathlib import Path


def summarize(samples, reports, rank, merged_path, taxonomy_path):
    # Extracted from the source Kraken summary; lineage indentation and rank
    # filtering are corrected here while clade counts remain unchanged.
    rank_letters = {"D": "k__", "P": "p__", "C": "c__", "O": "o__", "F": "f__", "G": "g__", "S": "s__"}
    wanted = rank.strip().upper()
    if wanted not in rank_letters:
        raise ValueError(f"Kraken taxonomy rank must be one of {sorted(rank_letters)}")
    if len(samples) != len(reports) or not samples or len(set(samples)) != len(samples):
        raise ValueError("A unique sample ID is required for every Kraken report")
    merged_path, taxonomy_path = Path(merged_path), Path(taxonomy_path)
    merged_path.parent.mkdir(parents=True, exist_ok=True)
    taxonomy_path.parent.mkdir(parents=True, exist_ok=True)
    table = {}
    with merged_path.open("w", encoding="utf-8") as handle:
        handle.write("sample_id\tpercent\tclade_reads\ttaxon_reads\trank_code\ttaxid\ttaxon_name\n")
        for sample, report in zip(samples, reports):
            stack = {}
            rows = []
            parsed = 0
            for line in Path(report).read_text(encoding="utf-8", errors="replace").splitlines():
                if not line.strip():
                    continue
                fields = line.split("\t")
                if len(fields) != 6:
                    raise ValueError(f"Malformed Kraken2 report for sample {sample}: expected 6 fields")
                parsed += 1
                percent, clade, direct, rank_code, taxid, name = (
                    float(fields[0]),
                    int(fields[1]),
                    int(fields[2]),
                    fields[3].strip(),
                    fields[4].strip(),
                    fields[5].strip(),
                )
                depth = len(fields[5]) - len(fields[5].lstrip(" "))
                stack[depth] = (rank_code, name)
                for key in [k for k in stack if k > depth]:
                    del stack[key]
                handle.write(f"{sample}\t{percent}\t{clade}\t{direct}\t{rank_code}\t{taxid}\t{name}\n")
                if rank_code == wanted:
                    lineage = "|".join(
                        rank_letters.get(stack[d][0], stack[d][0]) + stack[d][1] for d in sorted(stack)
                    )
                    rows.append((lineage, clade, taxid))
            if not parsed:
                raise ValueError(f"Empty Kraken2 report for sample {sample}")
            for lineage, clade, taxid in rows:
                per_sample = table.setdefault(lineage, {})
                if sample in per_sample:
                    raise ValueError(
                        f"Duplicate Kraken2 lineage in sample {sample}, taxid {taxid}: {lineage}"
                    )
                per_sample[sample] = clade
    with taxonomy_path.open("w", encoding="utf-8") as handle:
        handle.write("taxonomy\t" + "\t".join(samples) + "\n")
        for lineage in sorted(table):
            values = [str(table[lineage].get(sample, 0)) for sample in samples]
            handle.write(lineage + "\t" + "\t".join(values) + "\n")
    if not taxonomy_path.stat().st_size:
        raise ValueError("Kraken taxonomy table is empty")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--samples", nargs="+", required=True)
    parser.add_argument("--reports", nargs="+", required=True)
    parser.add_argument("--rank", required=True)
    parser.add_argument("--merged", required=True)
    parser.add_argument("--taxonomy", required=True)
    args = parser.parse_args()
    summarize(args.samples, args.reports, args.rank, args.merged, args.taxonomy)


if __name__ == "__main__":
    main()
