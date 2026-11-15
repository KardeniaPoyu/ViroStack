#!/usr/bin/env python3
"""Count, total length and N50 of the contigs at least --min-length long (example module)."""

import argparse
import gzip
from pathlib import Path


def lengths(path: Path) -> list[int]:
    opener = gzip.open if path.suffix == ".gz" else open
    found, current = [], None
    with opener(path, "rt") as handle:
        for line in handle:
            if line.startswith(">"):
                if current is not None:
                    found.append(current)
                current = 0
            elif current is not None:
                current += len(line.strip())
    if current is not None:
        found.append(current)
    return found


def n50(values: list[int]) -> int:
    total, running = sum(values), 0
    for value in sorted(values, reverse=True):
        running += value
        if running * 2 >= total:
            return value
    return 0


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--contigs", type=Path, required=True)
    parser.add_argument("--min-length", type=int, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    kept = [value for value in lengths(args.contigs) if value >= args.min_length]
    args.output.write_text(f"contigs\ttotal_bp\tn50_bp\n{len(kept)}\t{sum(kept)}\t{n50(kept)}\n")


if __name__ == "__main__":
    main()
