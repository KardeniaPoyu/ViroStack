"""Table and sequence IO used by the context evidence adapter."""

from __future__ import annotations

import csv, hashlib
import sys

from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from lib.fasta import open_fasta  # noqa: E402


def read(path, required=(), delimiter="\t"):
    with Path(path).open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter=delimiter)
        fields = reader.fieldnames or []
        if not fields or len(fields) != len(set(fields)) or not set(required) <= set(fields):
            raise ValueError(f"invalid/missing/duplicate header in {path}; required: {required}")
        rows = list(reader)
        if any(None in row or any(v is None for v in row.values()) for row in rows):
            raise ValueError(f"ragged rows in {path}")
        return rows, fields


def write(path, rows, fields):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def digest(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def fasta(path):
    records = {}
    name = None
    with open_fasta(path) as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                name = line[1:].split()[0]
                if not name or name in records:
                    raise ValueError(f"duplicate/blank FASTA ID in {path}: {name}")
                records[name] = ""
            elif name is None:
                raise ValueError(f"sequence before FASTA header in {path}")
            else:
                records[name] += line.upper()
    if any(not seq for seq in records.values()):
        raise ValueError(f"empty FASTA sequence in {path}")
    return records
