"""Small IO/command helpers shared by sequence-processing adapters."""

from __future__ import annotations

import csv
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
# A user's FASTA may be gzip (audit V37): a script with its own parser opens it with `open_fasta`,
# and hands a tool plain text with `copy_fasta` (a copy) or `tool_input` (the path itself when plain).
from lib.fasta import copy_fasta, fasta_records, open_fasta, tool_input  # noqa: E402, F401


def fasta(path):
    """Read FASTA (plain or gzip, audit V37) without changing IDs; reject ambiguous duplicate identifiers.

    Records come from the shared reader in ``lib/fasta.py``; sequences are upper-cased here.
    """
    records = []
    seen = set()
    for identifier, description, sequence in fasta_records(path):
        if identifier in seen:
            raise ValueError(f"Duplicate FASTA ID: {identifier} in {path}")
        seen.add(identifier)
        if not sequence:
            raise ValueError(f"Empty sequence: {identifier} in {path}")
        records.append((identifier, description, sequence.upper()))
    return records


def write_fasta(path, records):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as handle:
        for identifier, sequence in records:
            handle.write(">" + identifier + "\n")
            for offset in range(0, len(sequence), 80):
                handle.write(sequence[offset : offset + 80] + "\n")


def table(path, fields, rows):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def sha(path):
    result = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            result.update(chunk)
    return result.hexdigest()


def status(path, state, **details):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps({"output_schema_version": 1, "state": state, **details}, indent=2) + "\n")


def run(argv, log, cwd=None, env=None):
    path = Path(log)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("a") as handle:
        handle.write("\ncommand: " + json.dumps([str(x) for x in argv]) + "\n")
        handle.flush()
        subprocess.run(
            [str(x) for x in argv], cwd=cwd, env=env, stdout=handle, stderr=subprocess.STDOUT, check=True
        )


def attempt(root):
    root = Path(root)
    root.mkdir(parents=True, exist_ok=True)
    return Path(tempfile.mkdtemp(prefix="attempt-", dir=root))


def require(path):
    path = Path(path)
    if not path.is_file():
        raise ValueError(f"Tool completed without expected output: {path}")
    return path


def copy(source, destination):
    destination = Path(destination)
    destination.parent.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(require(source), destination)
