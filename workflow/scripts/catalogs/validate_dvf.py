"""Acceptance of a DeepVirFinder prediction table against the sequences it was given.

A table with the right header is not enough: a crashed worker, a truncated write or a stale file
can still have one. Every sequence DeepVirFinder should have scored (at least the minimum length
and at most 30% N, the script's own filter) must appear exactly once, with its true length and a
score and p-value between 0 and 1, and nothing else may appear.
"""

from __future__ import annotations

import csv
from pathlib import Path

MAX_N_RATIO = 0.3  # FastaStreamReader default in the protocol script
COLUMNS = ("name", "len", "score", "pvalue")


def expected_lengths(query: Path, minimum: int) -> dict[str, int]:
    """Header -> length of the sequences the protocol script scores (same parsing as its reader)."""
    expected, header, parts = {}, None, []

    def emit():
        if header is not None and parts:
            sequence = "".join(parts)
            if len(sequence) >= minimum and sequence.upper().count("N") / len(sequence) <= MAX_N_RATIO:
                if header in expected:
                    raise ValueError(f"Duplicate FASTA header given to DeepVirFinder: {header}")
                expected[header] = len(sequence)

    with Path(query).open() as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                emit()
                header, parts = line[1:], []
            else:
                parts.append(line)
    emit()
    return expected


def unit_number(text: str, name: str, column: str) -> float:
    value = float(text)
    if not 0.0 <= value <= 1.0:
        raise ValueError(f"DeepVirFinder {column} {text} outside [0, 1] for {name}")
    return value


def validate(predictions: Path, query: Path, minimum: int) -> int:
    """Number of scored sequences; raises ValueError naming the first problems found."""
    expected = expected_lengths(query, minimum)
    seen: dict[str, int] = {}
    with Path(predictions).open() as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if tuple(reader.fieldnames or ()) != COLUMNS:
            raise ValueError(f"Malformed DeepVirFinder predictions: header {reader.fieldnames}")
        for row in reader:
            name = row["name"]
            if name in seen:
                raise ValueError(f"DeepVirFinder scored {name} twice")
            seen[name] = int(row["len"])
            unit_number(row["score"], name, "score")
            unit_number(row["pvalue"], name, "p-value")
    unexpected = sorted(set(seen) - set(expected))
    missing = sorted(set(expected) - set(seen))
    wrong_length = sorted(name for name in set(seen) & set(expected) if seen[name] != expected[name])
    problems = []
    if missing:
        problems.append(f"{len(missing)} sequences not scored (first: {missing[0]})")
    if unexpected:
        problems.append(f"{len(unexpected)} rows for sequences not given (first: {unexpected[0]})")
    if wrong_length:
        problems.append(f"{len(wrong_length)} rows with a wrong length (first: {wrong_length[0]})")
    if problems:
        raise ValueError("DeepVirFinder predictions do not match the input: " + "; ".join(problems))
    return len(seen)
