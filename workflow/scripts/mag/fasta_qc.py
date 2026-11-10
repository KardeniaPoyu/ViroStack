#!/usr/bin/env python3
"""Validate iPHoP nucleotide input before deliberately bypassing its internal QC."""

import argparse
import csv
import hashlib
from pathlib import Path


def fasta(path):
    name, chunks = None, []
    with open(path) as handle:
        for line in handle:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(chunks).upper()
                name, chunks = line[1:].split()[0], []
            elif line.strip():
                if name is None:
                    raise ValueError(f"sequence before FASTA header: {path}")
                chunks.append(line.strip())
        if name is not None:
            yield name, "".join(chunks).upper()


def validate(path, receipt):
    seen = set()
    for name, seq in fasta(path):
        if name in seen or not seq or set(seq) - set("ACGTN") or seq.count("N") / len(seq) > 0.10:
            raise ValueError(f"iPHoP input QC failed: {name}; duplicate/empty/non-ACGTN/>10% N")
        seen.add(name)
    if not seen:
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


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input", required=True)
    p.add_argument("--receipt", required=True)
    a = p.parse_args()
    validate(a.input, a.receipt)
