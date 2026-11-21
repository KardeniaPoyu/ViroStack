"""Read the retained flag table at its recorded representative axis."""

from lib.states import EMPTY_CANDIDATES
from lib.tables import read_legacy_tsv


FLAG_COLUMNS = {
    "likely_bacterial": "likely_bacterial",
    "plasmid_like": "plasmid_like",
    "flags": "contamination_flags",
    "reason": "contamination_flag_reason",
}


def read_flags(path, expected):
    """Flags are carried over unchanged; they never remove or reorder a vOTU."""
    flags = {}
    for row in read_legacy_tsv(path)[1]:
        votu = row.get("votu", "")
        if not votu or votu in flags or any(key not in row for key in FLAG_COLUMNS):
            raise ValueError(f"Duplicate vOTU or missing flag column: {path}")
        flags[votu] = {column: row[key] for key, column in FLAG_COLUMNS.items()}
    if set(flags) != expected:
        raise ValueError("contamination_flags and catalog IDs differ")
    return flags


def flags(read):
    if read.states["contamination_flags"] != EMPTY_CANDIDATES:
        read.views["contamination_flags"] = read_flags(read.inputs["contamination_flags"], read.expected)
