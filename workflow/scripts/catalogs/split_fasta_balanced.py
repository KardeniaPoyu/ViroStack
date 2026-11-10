#!/usr/bin/env python3
"""Split FASTA records across a fixed number of approximately balanced shards."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path


def records(path: Path):
    header = None
    chunks: list[str] = []
    with path.open(encoding="utf-8") as handle:
        for line in handle:
            if line.startswith(">"):
                if header is not None:
                    yield header, "".join(chunks)
                header = line.rstrip("\n")
                chunks = []
            elif header is not None:
                chunks.append(line.strip())
    if header is not None:
        yield header, "".join(chunks)


def split_fasta(input_fasta: Path, output_dir: Path, shard_count: int, prefix: str):
    if shard_count < 1:
        raise ValueError("shard_count must be positive")
    seqs = list(records(input_fasta))
    output_dir.mkdir(parents=True, exist_ok=True)
    buckets: list[list[tuple[str, str]]] = [[] for _ in range(shard_count)]
    loads = [0] * shard_count
    for header, sequence in sorted(seqs, key=lambda item: len(item[1]), reverse=True):
        target = min(range(shard_count), key=lambda index: loads[index])
        buckets[target].append((header, sequence))
        loads[target] += len(sequence)
    rows = []
    for index, bucket in enumerate(buckets):
        path = output_dir / f"{prefix}_{index:03d}.fa"
        with path.open("w", encoding="utf-8") as handle:
            for header, sequence in bucket:
                handle.write(header + "\n")
                for start in range(0, len(sequence), 80):
                    handle.write(sequence[start : start + 80] + "\n")
        rows.append(
            {"shard": f"{index:03d}", "path": str(path), "records": len(bucket), "bases": loads[index]}
        )
    return rows


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--shards", type=int, required=True)
    parser.add_argument("--prefix", default="shard")
    parser.add_argument("--manifest", type=Path, required=True)
    args = parser.parse_args()
    rows = split_fasta(args.input, args.output_dir, args.shards, args.prefix)
    args.manifest.parent.mkdir(parents=True, exist_ok=True)
    with args.manifest.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=["shard", "path", "records", "bases"], delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    print(f"records={sum(row['records'] for row in rows)} shards={len(rows)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
