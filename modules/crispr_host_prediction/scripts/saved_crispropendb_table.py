"""Read saved CRISPROpenDB host prediction rows."""

import csv
from pathlib import Path

CRISPROPENDB_STATUSES = (
    "predicted",
    "unresolved_host",
    "no_spacer_match_at_threshold",
    "no_alignment_hit_reported",
)


def read_crispropendb(path):
    """Per-vOTU CrisprOpenDB evidence; the method-specific row status is kept verbatim.

    ``crispropendb_host`` is set only for rows the method reports as predicted, so an
    unresolved or absent prediction never looks like a host.
    """
    out = {}
    with Path(path).open(newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            votu = row.get("virus_id", "")
            status = row.get("status", "")
            if not votu or votu in out:
                raise ValueError("Duplicate or missing CrisprOpenDB virus_id")
            if status not in CRISPROPENDB_STATUSES:
                raise ValueError(f"Unknown CrisprOpenDB row status: {status!r}")
            predicted = status == "predicted"
            if predicted and not row.get("host"):
                raise ValueError("Predicted CrisprOpenDB row without a host")
            out[votu] = {
                "crispropendb_host": row["host"] if predicted else "",
                "crispropendb_native_level": row.get("native_level", ""),
                "crispropendb_host_rank": row.get("host_rank", "") if predicted else "",
                "crispropendb_status": status,
            }
    return out
