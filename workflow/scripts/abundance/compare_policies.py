#!/usr/bin/env python3
"""Compare primary and strict mapping matrices without selecting results post hoc."""

from __future__ import annotations
import argparse, csv, math
from pathlib import Path


def matrix(path):
    with Path(path).open(newline="") as h:
        r = csv.DictReader(h, delimiter="\t")
        samples = r.fieldnames[1:]
        data = {s: {} for s in samples}
        seen = set()
        for row in r:
            if row["vOTU"] in seen:
                raise ValueError(f"Duplicate vOTU in {path}: {row['vOTU']}")
            seen.add(row["vOTU"])
            for s in samples:
                data[s][row["vOTU"]] = float(row[s])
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
    if len(a) < 2:
        return 1.0 if a == b else 0.0
    x, y = ranks(a), ranks(b)
    mx = sum(x) / len(x)
    my = sum(y) / len(y)
    num = sum((u - mx) * (v - my) for u, v in zip(x, y))
    dx = sum((u - mx) ** 2 for u in x)
    dy = sum((v - my) ** 2 for v in y)
    return num / math.sqrt(dx * dy) if dx and dy else (1.0 if x == y else 0.0)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--primary", required=True)
    p.add_argument("--strict", required=True)
    p.add_argument("--output", required=True)
    a = p.parse_args()
    samples, x = matrix(a.primary)
    samples2, y = matrix(a.strict)
    if samples != samples2 or any(set(x[s]) != set(y[s]) for s in samples):
        raise ValueError("mapping policy matrices differ in samples or vOTUs")
    out = Path(a.output)
    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open("w", newline="") as h:
        w = csv.writer(h, delimiter="\t")
        w.writerow(
            [
                "sample_id",
                "primary_detected",
                "strict_detected",
                "strict_over_primary",
                "detected_jaccard",
                "spearman_tpm",
            ]
        )
        for s in samples:
            pa = {k for k, v in x[s].items() if v > 0}
            st = {k for k, v in y[s].items() if v > 0}
            union = sorted(pa | st)
            w.writerow(
                [
                    s,
                    len(pa),
                    len(st),
                    f"{len(st)/len(pa) if pa else 0:.6f}",
                    f"{len(pa&st)/len(pa|st) if pa|st else 1:.6f}",
                    f"{corr([x[s][k] for k in union],[y[s][k] for k in union]):.6f}",
                ]
            )


if __name__ == "__main__":
    main()
