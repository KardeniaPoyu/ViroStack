"""Read the existing representative quality table for the legacy view."""

from lib.tables import read_legacy_tsv


def quality(read):
    rows = {}
    for row in read_legacy_tsv(read.inputs["checkv"])[1]:
        name = row.get("contig_id", "")
        if not name or name in rows:
            raise ValueError("Duplicate or missing CheckV contig_id")
        cells = {
            key if key.startswith("checkv_") else f"checkv_{key}": value
            for key, value in row.items()
            if key != "contig_id"
        }
        cells.pop("checkv_state", None)
        rows[name] = cells
    if rows.keys() != read.expected:
        raise ValueError("CheckV and catalog IDs differ")
    read.views["checkv"] = rows
