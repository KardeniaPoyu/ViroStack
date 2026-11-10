"""Validate catalog identity before aggregating read profiles."""

from __future__ import annotations
import argparse, sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "catalogs"))
from common import fasta, run, status
from aggregate_coverm import profile, samples


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--samples", required=True)
    p.add_argument("--catalog", required=True)
    p.add_argument("--profiles", required=True)
    p.add_argument("--output", required=True)
    p.add_argument("--log", required=True)
    p.add_argument("--primary-breadth", type=float, required=True)
    p.add_argument("--strict-breadth", type=float, required=True)
    a = p.parse_args()
    ids = samples(a.samples)
    expected = {row[0] for row in fasta(a.catalog)}
    for cutoff in (a.primary_breadth, a.strict_breadth):
        if not 0 <= cutoff <= 1:
            raise ValueError("Breadth must be a fraction between zero and one")
    for sample in ids:
        for policy in ("primary", "strict"):
            observed = profile(Path(a.profiles) / f"{sample}.{policy}.coverm.tsv")
            if set(observed) != expected:
                raise ValueError(f"Catalog/profile ID mismatch: {sample}/{policy}; missing is not zero")
    run(
        [
            sys.executable,
            Path(__file__).with_name("aggregate_coverm.py"),
            "--metadata",
            a.samples,
            "--profile-dir",
            a.profiles,
            "--output-dir",
            a.output,
            "--primary-breadth",
            a.primary_breadth,
            "--strict-breadth",
            a.strict_breadth,
        ],
        a.log,
    )
    status(
        Path(a.output) / "status.json",
        "succeeded" if expected else "no_candidates",
        samples=ids,
        reference_sequences=len(expected),
        protocol="bwa_coverm_primary_strict",
        interpretation="DNA abundance metrics; not expression",
    )


if __name__ == "__main__":
    main()
