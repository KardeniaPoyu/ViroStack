#!/usr/bin/env python3
"""Merge Kraken2 reports and build a single-rank clade-read taxonomy table.

Units: Kraken2 counts fragments. With ``--paired`` (the rule's mode) a fragment is a read pair, so
``clade_reads``, ``taxon_reads`` and every value of the taxonomy table count read pairs, and the
report's ``percent`` is 100 x clade / all fragments of the sample. ``kraken2_sample_totals.tsv`` gives
that denominator per sample (unclassified + root clade, in the same unit), so a proportion is a pair
count over a pair count; dividing by a read count (both mates) would halve it. At one rank the clades
do not overlap; across ranks they do (a genus clade contains its species), so never sum across ranks.
"""

import argparse
from pathlib import Path

COUNT_UNITS = ("read_pairs", "reads")
TOTAL_FIELDS = [
    "sample_id",
    "count_unit",
    "total_fragments",
    "unclassified",
    "classified",
    "rank",
    "rank_clade_total",
    "below_rank_or_unassigned",
]


def summarize(samples, reports, rank, merged_path, taxonomy_path, totals_path, count_unit):
    # Extracted from the source Kraken summary; lineage indentation and rank
    # filtering are corrected here while clade counts remain unchanged.
    rank_letters = {"D": "k__", "P": "p__", "C": "c__", "O": "o__", "F": "f__", "G": "g__", "S": "s__"}
    wanted = rank.strip().upper()
    if wanted not in rank_letters:
        raise ValueError(f"Kraken taxonomy rank must be one of {sorted(rank_letters)}")
    if len(samples) != len(reports) or not samples or len(set(samples)) != len(samples):
        raise ValueError("A unique sample ID is required for every Kraken report")
    if count_unit not in COUNT_UNITS:
        raise ValueError(f"Kraken count unit must be one of {COUNT_UNITS}")
    totals_path = Path(totals_path)
    totals_path.parent.mkdir(parents=True, exist_ok=True)
    totals = []
    merged_path, taxonomy_path = Path(merged_path), Path(taxonomy_path)
    merged_path.parent.mkdir(parents=True, exist_ok=True)
    taxonomy_path.parent.mkdir(parents=True, exist_ok=True)
    table = {}
    with merged_path.open("w", encoding="utf-8") as handle:
        handle.write(
            "sample_id\tpercent\tclade_reads\ttaxon_reads\trank_code\ttaxid\ttaxon_name\tcount_unit\n"
        )
        for sample, report in zip(samples, reports):
            stack = {}
            rows = []
            parsed = 0
            unclassified = classified = rank_total = 0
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
                handle.write(
                    f"{sample}\t{percent}\t{clade}\t{direct}\t{rank_code}\t{taxid}\t{name}\t{count_unit}\n"
                )
                if rank_code == "U" and taxid == "0":
                    unclassified += clade
                elif rank_code == "R" and taxid == "1":
                    classified += clade
                if rank_code == wanted:
                    rank_total += clade
                    lineage = "|".join(
                        rank_letters.get(stack[d][0], stack[d][0]) + stack[d][1] for d in sorted(stack)
                    )
                    rows.append((lineage, clade, taxid))
            if not parsed:
                raise ValueError(f"Empty Kraken2 report for sample {sample}")
            if rank_total > classified:
                raise ValueError(
                    f"Kraken2 report for sample {sample}: rank {wanted} clades exceed the root clade"
                )
            totals.append(
                {
                    "sample_id": sample,
                    "count_unit": count_unit,
                    "total_fragments": unclassified + classified,
                    "unclassified": unclassified,
                    "classified": classified,
                    "rank": wanted,
                    "rank_clade_total": rank_total,
                    "below_rank_or_unassigned": unclassified + classified - rank_total,
                }
            )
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
    with totals_path.open("w", encoding="utf-8") as handle:
        handle.write("\t".join(TOTAL_FIELDS) + "\n")
        for row in totals:
            handle.write("\t".join(str(row[field]) for field in TOTAL_FIELDS) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--samples", nargs="+", required=True)
    parser.add_argument("--reports", nargs="+", required=True)
    parser.add_argument("--rank", required=True)
    parser.add_argument("--merged", required=True)
    parser.add_argument("--taxonomy", required=True)
    parser.add_argument("--totals", required=True)
    parser.add_argument("--count-unit", required=True, choices=COUNT_UNITS)
    args = parser.parse_args()
    summarize(args.samples, args.reports, args.rank, args.merged, args.taxonomy, args.totals, args.count_unit)


if __name__ == "__main__":
    main()
