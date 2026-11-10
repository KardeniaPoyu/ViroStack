"""Minimal FASTA reading for summaries; sequences are never rewritten."""

from __future__ import annotations

from pathlib import Path
from typing import Iterator


def read_fasta(path: Path | str) -> Iterator[tuple[str, str]]:
    """Yield ``(identifier, sequence)``; the identifier is the header up to the first whitespace."""
    identifier = None
    parts: list[str] = []
    with Path(path).open(encoding="utf-8") as handle:
        for line in handle:
            line = line.strip()
            if line.startswith(">"):
                if identifier is not None:
                    yield identifier, "".join(parts)
                fields = line[1:].split()
                if not fields:
                    raise ValueError(f"{path}: FASTA record without an identifier")
                identifier, parts = fields[0], []
            elif line:
                if identifier is None:
                    raise ValueError(f"{path}: sequence data before the first header")
                parts.append(line)
    if identifier is not None:
        yield identifier, "".join(parts)


def sequence_lengths(path: Path | str) -> dict[str, int]:
    """Length per identifier; duplicate identifiers are an error."""
    lengths: dict[str, int] = {}
    for identifier, sequence in read_fasta(path):
        if identifier in lengths:
            raise ValueError(f"{path}: duplicate FASTA identifier {identifier}")
        lengths[identifier] = len(sequence)
    return lengths


def n50(lengths: list[int]) -> int | None:
    """Length of the contig at which the descending cumulative sum first reaches half the total."""
    total = sum(lengths)
    if not total:
        return None
    running = 0
    for length in sorted(lengths, reverse=True):
        running += length
        if 2 * running >= total:
            return length
    raise AssertionError("unreachable")
