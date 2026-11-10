#!/usr/bin/env python3
"""Adapters for explicit reference search and metadata joins."""

import argparse
import gzip
import subprocess
from pathlib import Path


def join(left, right, key_left, key_right, output):
    # Left join semantics retained from the source rule: the first matching
    # ICTV row wins, unmatched left rows receive empty fields.
    def load(path):
        with open(path, encoding="utf-8", errors="replace") as handle:
            rows = [line.rstrip("\n").split("\t") for line in handle if line.strip()]
        if not rows:
            raise ValueError(f"empty table: {path}")
        return rows[0], rows[1:]

    left_header, left_rows = load(left)
    right_header, right_rows = load(right)
    if key_left not in left_header or key_right not in right_header:
        raise ValueError("Join keys must be explicit existing columns")
    left_index = left_header.index(key_left)
    right_index = right_header.index(key_right)
    right_by_key = {}
    for row in right_rows:
        if len(row) > right_index:
            right_by_key.setdefault(row[right_index], row)
    Path(output).parent.mkdir(parents=True, exist_ok=True)
    with open(output, "w", encoding="utf-8") as handle:
        handle.write("\t".join(left_header + [f"ictv__{name}" for name in right_header]) + "\n")
        for row in left_rows:
            key = row[left_index] if len(row) > left_index else ""
            extra = right_by_key.get(key)
            if extra is None:
                extra = [""] * len(right_header)
            handle.write("\t".join(row + extra) + "\n")


def faprotax(taxonomy, database, fmt, output, script=None):
    table_path = Path(taxonomy)
    if table_path.name.lower().endswith((".biom", ".biom.gz")):
        raise ValueError("FAPROTAX adapter accepts TSV, not BIOM")
    opener = gzip.open if table_path.name.lower().endswith(".gz") else open
    with opener(table_path, "rb") as handle:
        head = handle.read(4096)
    if head.startswith(b"\x89HDF\r\n\x1a\n") or head.lstrip().startswith((b"{", b"[")) or b"\x00" in head:
        raise ValueError("FAPROTAX adapter accepts TSV, not BIOM or binary input")
    script = (
        Path(script) if script else Path(__file__).resolve().parents[1] / "vendor/faprotax/collapse_table.py"
    )
    db = Path(database) / "FAPROTAX.txt"
    if not script.is_file() or not db.is_file():
        raise ValueError("FAPROTAX requires a script and a database directory containing FAPROTAX.txt")
    Path(output).parent.mkdir(parents=True, exist_ok=True)
    subprocess.run(
        ["python", str(script), "-i", str(taxonomy), "-o", str(output), "-g", str(db), "-d", fmt], check=True
    )
    if not Path(output).is_file() or not Path(output).stat().st_size:
        raise ValueError("FAPROTAX produced no table")


def main():
    parser = argparse.ArgumentParser()
    sub = parser.add_subparsers(dest="command", required=True)
    p = sub.add_parser("join")
    for key in ("left", "right", "key-left", "key-right", "output"):
        p.add_argument("--" + key, required=True)
    p = sub.add_parser("faprotax")
    for key in ("taxonomy", "database", "format", "output"):
        p.add_argument("--" + key, required=True)
    p.add_argument("--script")
    a = parser.parse_args()
    if a.command == "join":
        join(a.left, a.right, a.key_left, a.key_right, a.output)
    else:
        faprotax(a.taxonomy, a.database, a.format, a.output, a.script)


if __name__ == "__main__":
    main()
