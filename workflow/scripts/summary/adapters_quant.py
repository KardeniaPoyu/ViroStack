"""Native readers for one DRAM-v gene table or one coherent four-matrix abundance set."""

from __future__ import annotations

import csv
import re
from pathlib import Path

from lib.abundance_bundle import (
    AbundanceBundle as AbundanceBundle,
    read_abundance_bundle as read_abundance_bundle,
)
from lib.tables import read_tsv
from source_functions import dramv_records

ORF_FIELDS = ("gene_id", "orf_id", "", "Unnamed: 0", "gene")
COORDINATES = ("start_position", "end_position")
ORF_POSITION = re.compile(r"[0-9]+(?:\.0+)?")


def _positive_position(raw):
    """A DRAM position is an integer; older tabular exports may serialize it as N.0."""
    if not ORF_POSITION.fullmatch(raw):
        return None
    position = int(raw.partition(".")[0])
    return position if position else None


def read_dramv_table(path, expected):
    """Validate selected scaffolds and recorded gene identities before the shared aggregation.

    DRAM-v's native gene ID is an unnamed pandas index. Some historical exports omit it
    and carry per-scaffold gene positions or coordinates instead. A projection with no
    gene axis can still be summarized using its individual rows.
    """
    # Keep the native reader's streaming behavior for large gene tables.
    with Path(path).open(newline="", encoding="utf-8") as handle:
        reader = csv.reader(handle, delimiter="\t")
        fields = next(reader, [])
        if "scaffold" not in fields:
            raise ValueError(f"{path}: missing required columns ['scaffold']")
        if len(fields) != len(set(fields)):
            raise ValueError(f"{path}: duplicate column names")
        return dramv_records(_dramv_rows(path, fields, reader, expected))


def _dramv_rows(path, fields, reader, expected):
    orf_field = next((name for name in ORF_FIELDS if name in fields), None)
    placed = "gene_position" in fields
    coordinate_columns = set(COORDINATES).intersection(fields)
    if coordinate_columns and len(coordinate_columns) != len(COORDINATES):
        raise ValueError(f"{path}: incomplete DRAM-v gene coordinates")
    seen_ids, seen_positions, seen_coordinates = set(), set(), set()
    for cells in reader:
        if len(cells) != len(fields):
            raise ValueError(f"{path}:{reader.line_num}: expected {len(fields)} fields, found {len(cells)}")
        row = dict(zip(fields, cells))
        scaffold = row["scaffold"]
        if not scaffold.strip():
            raise ValueError(f"{path}: blank scaffold in DRAM-v table")
        if scaffold not in expected:
            raise ValueError(f"{path}: unknown scaffold {scaffold!r}")
        if orf_field is not None:
            orf = row[orf_field]
            if not orf.strip():
                raise ValueError(f"{path}: blank ORF ID on {scaffold!r}")
            if orf in seen_ids:
                raise ValueError(f"{path}: duplicate ORF ID {orf!r}")
            seen_ids.add(orf)
        if placed:
            position = _positive_position(row["gene_position"].strip())
            if position is None:
                raise ValueError(f"{path}: invalid gene position on {scaffold!r}")
            key = scaffold, position
            if key in seen_positions:
                raise ValueError(f"{path}: duplicate gene position {position} on {scaffold!r}")
            seen_positions.add(key)
        if coordinate_columns:
            start, end = (_positive_position(row[column].strip()) for column in COORDINATES)
            if start is None or end is None or end < start:
                raise ValueError(f"{path}: invalid gene coordinates on {scaffold!r}")
            key = scaffold, start, end
            if key in seen_coordinates:
                raise ValueError(f"{path}: duplicate gene coordinates on {scaffold!r}: {start}-{end}")
            seen_coordinates.add(key)
        yield row
