"""Validate catalog identity, then aggregate the CoverM profiles of one optional policy."""

from __future__ import annotations

import sys as _owner_sys
from pathlib import Path as _OwnerPath

_SOURCE_CONTEXT = _OwnerPath(__file__).resolve().parents[3] / "workflow/scripts/abundance/summarize.py"
_owner_sys.path.insert(0, str(_SOURCE_CONTEXT.parent))

import argparse, sys
from pathlib import Path

sys.path.insert(0, str(_SOURCE_CONTEXT.resolve().parents[1] / "catalogs"))
from common import fasta, run, status
from aggregate_coverm import profile, samples


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--samples", required=True)
    p.add_argument("--catalog", required=True)
    p.add_argument("--profiles", required=True)
    p.add_argument("--output", required=True)
    p.add_argument("--log", required=True)
    p.add_argument("--policy", choices=["primary", "strict"], required=True)
    p.add_argument("--breadth", type=float, required=True)
    a = p.parse_args()
    ids = samples(a.samples)
    expected = {row[0] for row in fasta(a.catalog)}
    if not 0 <= a.breadth <= 1:
        raise ValueError("Breadth must be a fraction between zero and one")
    for sample in ids:
        observed = profile(Path(a.profiles) / f"{sample}.{a.policy}.coverm.tsv")
        if set(observed) != expected:
            raise ValueError(f"Catalog/profile ID mismatch: {sample}/{a.policy}; missing is not zero")
    run(
        [
            sys.executable,
            _SOURCE_CONTEXT.with_name("aggregate_coverm.py"),
            "--metadata",
            a.samples,
            "--profile-dir",
            a.profiles,
            "--output-dir",
            a.output,
            "--policy",
            a.policy,
            "--breadth",
            a.breadth,
        ],
        a.log,
    )
    status(
        Path(a.output) / "status.json",
        "completed" if expected else "empty_candidates",
        samples=ids,
        reference_sequences=len(expected),
        protocol="bwa_coverm_" + a.policy,
        policy="coverm_" + a.policy,
        min_reference_breadth_fraction=a.breadth,
        breadth_filtered=True,
        interpretation="DNA abundance metrics; not expression",
    )


if __name__ == "__main__":
    main()
