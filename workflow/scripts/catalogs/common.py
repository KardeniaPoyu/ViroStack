"""Small IO/command helpers shared by sequence-processing adapters."""

from __future__ import annotations

import csv
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import tempfile


def fasta(path):
    """Read FASTA without changing IDs; reject ambiguous duplicate identifiers."""
    records = []
    seen = set()
    identifier = description = None
    parts = []

    def emit():
        sequence = "".join(parts).upper()
        if not sequence:
            raise ValueError(f"Empty sequence: {identifier} in {path}")
        records.append((identifier, description, sequence))

    with Path(path).open() as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if identifier is not None:
                    emit()
                description = line[1:].strip()
                if not description:
                    raise ValueError(f"Empty FASTA header: {path}")
                identifier = description.split()[0]
                if identifier in seen:
                    raise ValueError(f"Duplicate FASTA ID: {identifier} in {path}")
                seen.add(identifier)
                parts = []
            elif identifier is None:
                raise ValueError(f"Sequence before FASTA header: {path}")
            else:
                parts.append(line)
    if identifier is not None:
        emit()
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
