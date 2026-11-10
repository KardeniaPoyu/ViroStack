#!/usr/bin/env python3
"""Aggregate paired primary/strict CoverM profiles into auditable vOTU matrices."""

from __future__ import annotations
import argparse, csv, math
from pathlib import Path

METRICS = {
    "Read Count": "counts",
    "TPM": "tpm",
    "RPKM": "rpkm",
    "Mean": "mean_depth",
    "Covered Fraction": "breadth_fraction",
}


def samples(path):
    with Path(path).open(newline="") as h:
        out = [
            r.get("sample_id") or r["sample"]
            for r in csv.DictReader(h, delimiter="\t")
            if r.get("sample_id") or r.get("sample")
        ]
    if len(out) != len(set(out)):
        raise ValueError("duplicate metadata sample")
    return sorted(out)


def profile(path):
    with Path(path).open(newline="") as h:
        reader = csv.DictReader(h, delimiter="\t")
        fields = reader.fieldnames or []
        if not fields or fields[0] != "Contig":
            raise ValueError(f"invalid CoverM profile: {path}")
        cols = {
            metric: next((x for x in fields[1:] if x.endswith(" " + label)), None)
            for label, metric in METRICS.items()
        }
        if any(v is None for v in cols.values()):
            raise ValueError(f"missing CoverM metric: {path}")
        result = {}
        for row in reader:
            identifier = row["Contig"]
            if not identifier or identifier in result:
                raise ValueError(f"duplicate/empty CoverM ID: {path}")
            values = {m: float(row[c]) for m, c in cols.items()}
            if any(not math.isfinite(v) or v < 0 for v in values.values()):
                raise ValueError(f"invalid CoverM metric: {path}")
            if values["breadth_fraction"] > 1:
                raise ValueError(f"CoverM breadth outside fraction range: {path}")
            result[identifier] = values
        return result


def matrix(path, features, sample_ids, data, metric, breadth=None):
    with Path(path).open("w", newline="") as h:
        w = csv.writer(h, delimiter="\t")
        w.writerow(["vOTU"] + sample_ids)
        for f in features:
            w.writerow(
                [f]
                + [
                    f'{(data[s][f][metric] if breadth is None or data[s][f]["breadth_fraction"]>=breadth else 0):.6f}'
                    for s in sample_ids
                ]
            )


def main():
    a = argparse.ArgumentParser()
    a.add_argument("--metadata", required=True)
    a.add_argument("--profile-dir", type=Path, required=True)
    a.add_argument("--output-dir", type=Path, required=True)
    a.add_argument("--primary-breadth", type=float, required=True)
    a.add_argument("--strict-breadth", type=float, required=True)
    x = a.parse_args()
    ids = samples(x.metadata)
    sets = {}
    for policy, breadth in [("primary", x.primary_breadth), ("strict", x.strict_breadth)]:
        data = {s: profile(x.profile_dir / f"{s}.{policy}.coverm.tsv") for s in ids}
        feature_sets = {tuple(sorted(v)) for v in data.values()}
        if len(feature_sets) != 1:
            raise ValueError(f"reference set differs in {policy} profiles")
        features = list(next(iter(feature_sets)))
        sets[policy] = features
        x.output_dir.mkdir(parents=True, exist_ok=True)
        prefix = "" if policy == "primary" else "strict_"
        matrix(x.output_dir / (prefix + "votu_read_filtered_counts.tsv"), features, ids, data, "counts", None)
        for metric, name in [
            ("counts", "votu_counts_breadth_filtered.tsv"),
            ("tpm", "votu_tpm.tsv"),
            ("rpkm", "votu_rpkm.tsv"),
            ("mean_depth", "votu_mean_depth.tsv"),
            ("breadth_fraction", "votu_reference_breadth_fraction.tsv"),
        ]:
            matrix(x.output_dir / (prefix + name), features, ids, data, metric, breadth)
        with (x.output_dir / (prefix + "sample_mapping_summary.tsv")).open("w", newline="") as h:
            w = csv.writer(h, delimiter="\t")
            w.writerow(
                [
                    "sample_id",
                    "read_filtered_detected_votu",
                    "breadth_retained_votu",
                    "min_reference_breadth_fraction",
                    "policy",
                ]
            )
            for s in ids:
                w.writerow(
                    [
                        s,
                        sum(data[s][f]["counts"] > 0 for f in features),
                        sum(data[s][f]["breadth_fraction"] >= breadth for f in features),
                        breadth,
                        policy,
                    ]
                )
    if sets["primary"] != sets["strict"]:
        raise ValueError("primary and strict reference sets differ")


if __name__ == "__main__":
    main()
