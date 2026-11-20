#!/usr/bin/env python3
"""Compare primary and strict mapping matrices without selecting results post hoc.

Per sample: vOTUs detected (value above 0) under each policy, strict detections over primary ones,
the Jaccard index of the two detected sets, and the Spearman correlation of the two policies' values
over the vOTUs either policy detects. A statistic that is undefined is ``NA`` and its ``*_reason``
column says why (decision B5-D6, audit V41); the reason is empty when the value is a number:

* ``strict_over_primary``: ``no_primary_detection`` (zero denominator);
* ``detected_jaccard``: ``both_sets_empty`` (the Jaccard index of two empty sets);
* ``spearman_tpm``: ``both_sets_empty``, ``fewer_than_2_votus``, or ``no_rank_variance`` (one policy's
  values are all tied, so the ranks have no variance).
"""

from __future__ import annotations

import argparse
import csv
import math
from pathlib import Path

NA = "NA"
FIELDS = [
    "sample_id",
    "primary_detected",
    "strict_detected",
    "strict_over_primary",
    "detected_jaccard",
    "spearman_tpm",
    "strict_over_primary_reason",
    "detected_jaccard_reason",
    "spearman_tpm_reason",
]


def matrix(path):
    with Path(path).open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        samples = reader.fieldnames[1:]
        data = {sample: {} for sample in samples}
        seen = set()
        for row in reader:
            if row["vOTU"] in seen:
                raise ValueError(f"Duplicate vOTU in {path}: {row['vOTU']}")
            seen.add(row["vOTU"])
            for sample in samples:
                data[sample][row["vOTU"]] = float(row[sample])
    return samples, data


def ranks(values):
    order = sorted(range(len(values)), key=values.__getitem__)
    out = [0.0] * len(values)
    i = 0
    while i < len(order):
        j = i
        while j + 1 < len(order) and values[order[j + 1]] == values[order[i]]:
            j += 1
        rank = (i + j + 2) / 2
        for k in range(i, j + 1):
            out[order[k]] = rank
        i = j + 1
    return out


def corr(a, b):
    """(Spearman correlation, None) or (None, reason) when it cannot be computed."""
    if not a:
        return None, "both_sets_empty"
    if len(a) < 2:
        return None, "fewer_than_2_votus"
    x, y = ranks(a), ranks(b)
    mx = sum(x) / len(x)
    my = sum(y) / len(y)
    num = sum((u - mx) * (v - my) for u, v in zip(x, y))
    dx = sum((u - mx) ** 2 for u in x)
    dy = sum((v - my) ** 2 for v in y)
    if not dx or not dy:
        return None, "no_rank_variance"
    return num / math.sqrt(dx * dy), None


def cell(value):
    return NA if value is None else f"{value:.6f}"


def sample_row(sample, primary, strict):
    """One output row: the detected sets of both policies and the three statistics with their reasons."""
    detected_primary = {votu for votu, value in primary.items() if value > 0}
    detected_strict = {votu for votu, value in strict.items() if value > 0}
    union = sorted(detected_primary | detected_strict)
    ratio = len(detected_strict) / len(detected_primary) if detected_primary else None
    jaccard = len(detected_primary & detected_strict) / len(union) if union else None
    spearman, spearman_reason = corr([primary[k] for k in union], [strict[k] for k in union])
    return {
        "sample_id": sample,
        "primary_detected": len(detected_primary),
        "strict_detected": len(detected_strict),
        "strict_over_primary": cell(ratio),
        "detected_jaccard": cell(jaccard),
        "spearman_tpm": cell(spearman),
        "strict_over_primary_reason": "" if ratio is not None else "no_primary_detection",
        "detected_jaccard_reason": "" if jaccard is not None else "both_sets_empty",
        "spearman_tpm_reason": spearman_reason or "",
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--primary", required=True)
    parser.add_argument("--strict", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()
    samples, x = matrix(args.primary)
    samples2, y = matrix(args.strict)
    if samples != samples2 or any(set(x[s]) != set(y[s]) for s in samples):
        raise ValueError("mapping policy matrices differ in samples or vOTUs")
    out = Path(args.output)
    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=FIELDS, delimiter="\t")
        writer.writeheader()
        for sample in samples:
            writer.writerow(sample_row(sample, x[sample], y[sample]))


if __name__ == "__main__":
    main()
