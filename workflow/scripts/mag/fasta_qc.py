#!/usr/bin/env python3
"""Validate iPHoP nucleotide input before deliberately bypassing its internal QC."""

import argparse
import csv
import hashlib
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from lib.fasta import read_fasta


def fasta(path):
    """Yield uppercase sequences from the shared plain/gzip FASTA reader."""
    for name, sequence in read_fasta(path):
        yield name, sequence.upper()


def validate(path, receipt, *, allow_empty=False):
    seen = set()
    for name, seq in fasta(path):
        if name in seen or not seq or set(seq) - set("ACGTN") or seq.count("N") / len(seq) > 0.10:
            raise ValueError(f"iPHoP input QC failed: {name}; duplicate/empty/non-ACGTN/>10% N")
        seen.add(name)
    if not seen:
        if allow_empty:
            return 0
        raise ValueError("empty iPHoP query set")
    with open(path, "rb") as handle:
        hasher = hashlib.sha256()
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            hasher.update(chunk)
        digest = hasher.hexdigest()
    Path(receipt).parent.mkdir(parents=True, exist_ok=True)
    with open(receipt, "w") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["input", "sha256", "sequences", "status", "policy"])
        writer.writerow([str(path), digest, len(seen), "verified", "ACGTN;N<=10%;unique_ids"])
    return len(seen)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input", required=True)
    p.add_argument("--receipt", required=True)
    a = p.parse_args()
    validate(a.input, a.receipt)
