#!/usr/bin/env python3
"""Length and GC fraction of every contig, in input order: one row per contig, so chunks merge exactly."""

import argparse
from pathlib import Path


def rows(text: str) -> list[tuple[str, int, float]]:
    found, name, parts = [], None, []
    for line in text.splitlines() + [">"]:
        if line.startswith(">"):
            if name is not None:
                sequence = "".join(parts).upper()
                gc = sum(sequence.count(base) for base in "GCS")
                found.append((name, len(sequence), gc / len(sequence) if sequence else 0.0))
            name, parts = line[1:].split()[0] if line[1:].strip() else None, []
        else:
            parts.append(line.strip())
    return found


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--contigs", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args(argv)
    lines = ["contig\tlength\tgc_fraction\n"]
    lines += [f"{name}\t{length}\t{gc:.6f}\n" for name, length, gc in rows(args.contigs.read_text())]
    args.output.write_text("".join(lines))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
