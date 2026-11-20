#!/usr/bin/env python3
"""Adapters for explicit reference search and metadata joins."""

import argparse
import gzip
import re
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory


# A GenBank/RefSeq/WGS accession with an optional version (MN908947.3, NC_001416.1, JAAB01000001).
ACCESSION = re.compile(r"^(?P<base>[A-Z]{1,2}_?[A-Z]{0,4}[0-9]{5,})(?:\.(?P<version>[0-9]+))?$")
MATCH_ORDER = ("exact", "accession_without_version", "other_version")


def accession(key):
    """(accession without version, version or None) for an accession, else None."""
    found = ACCESSION.match(key)
    return (found["base"], found["version"]) if found else None


# The VMR lists the segments of a multipartite virus in one cell, "DNA-A: AJ457824; DNA-B: AJ457825"
# or "L: KX852316; M: KX852317; S: KX852318": pieces separated by ";" (also accepted: ","), each an
# accession with an optional "SEGMENT:" label.
CELL_SEPARATOR = re.compile(r"[;,]")


def cell_accessions(cell):
    """The accessions of an ICTV key cell, in order; ``[cell]`` when it is not a list of accessions.

    A cell is split only when every non-empty piece is an accession, after an optional segment label
    up to the last ":" is removed; any other cell (a name, a piece with a note) stays one key.
    """
    pieces = [piece.strip() for piece in CELL_SEPARATOR.split(cell)]
    found = [piece.rpartition(":")[2].strip() for piece in pieces if piece]
    if found and all(accession(item) for item in found) and found != [cell]:
        return found
    return [cell]


def join(left, right, key_left, key_right, output):
    """Left join of a table with an ICTV table on explicit key columns.

    A left key matches ICTV rows with the identical key; if there is none and both keys are
    accessions, it matches rows whose key is the same accession without a version on one side
    (``accession_without_version``), else rows of the same accession with another version
    (``other_version``). An ICTV cell listing several accessions (segments, ``cell_accessions``) is
    matched by each of them as well as by the whole cell (audit V24). Every matching ICTV row gives
    one output row (one-to-many is shown, never reduced to the first row); ``ictv_match`` names the
    kind, ``ictv_match_count`` the number of matching rows and ``ictv_matched_accession`` the
    accession of the ICTV cell that matched (the whole cell for a single key; several, joined by
    ";", when more than one piece of a cell matched). A left row without a match keeps one row with
    empty ICTV fields and ``none``.
    """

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
    # Index entries are (ICTV row number, the accession or key of its cell that is indexed).
    exact, by_accession = {}, {}
    for number, row in enumerate(right_rows):
        key = row[right_index].strip() if len(row) > right_index else ""
        if not key:
            continue
        exact.setdefault(key, []).append((number, key))
        pieces = cell_accessions(key)
        for piece in pieces if pieces != [key] else []:
            exact.setdefault(piece, []).append((number, piece))
        for piece in pieces:
            parsed = accession(piece)
            if parsed:
                by_accession.setdefault(parsed[0], []).append((parsed[1], number, piece))

    def rows_of(entries):
        """ICTV rows of index entries, each once in table order, with the pieces that matched it."""
        found = {}
        for number, piece in entries:
            found.setdefault(number, []).append(piece)
        return [(right_rows[number], ";".join(dict.fromkeys(found[number]))) for number in sorted(found)]

    Path(output).parent.mkdir(parents=True, exist_ok=True)
    with open(output, "w", encoding="utf-8") as handle:
        names = left_header + [f"ictv__{name}" for name in right_header]
        names += ["ictv_match", "ictv_match_count", "ictv_matched_accession"]
        handle.write("\t".join(names) + "\n")
        for row in left_rows:
            key = row[left_index].strip() if len(row) > left_index else ""
            kind, matches = "none", []
            if key in exact:
                kind, matches = "exact", rows_of(exact[key])
            elif accession(key):
                base, version = accession(key)
                found = {name: [] for name in MATCH_ORDER[1:]}
                for other, number, piece in by_accession.get(base, []):
                    same_base = version is None or other is None
                    found["accession_without_version" if same_base else "other_version"].append(
                        (number, piece)
                    )
                for name in MATCH_ORDER[1:]:
                    if found[name]:
                        kind, matches = name, rows_of(found[name])
                        break
            for extra, matched in matches or [([""] * len(right_header), "")]:
                extra = extra + [""] * (len(right_header) - len(extra))
                handle.write("\t".join(row + extra + [kind, str(len(matches)), matched]) + "\n")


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
    output = Path(output)
    output.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix=".faprotax-", dir=output.parent) as native:
        result = Path(native) / output.name
        subprocess.run(
            ["python", str(script), "-i", str(taxonomy), "-o", str(result), "-g", str(db), "-d", fmt],
            check=True,
        )
        if not result.is_file() or not result.stat().st_size:
            raise ValueError("FAPROTAX produced no table")
        result.replace(output)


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
