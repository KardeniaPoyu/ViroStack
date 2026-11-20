"""Publish counts from saved decisions.tsv and public statuses."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "workflow/scripts"))
from lib.categorical_sample_features import publish_counts  # noqa: E402
from lib.states import read_state  # noqa: E402
from lib.tables import read_tsv  # noqa: E402


CHECKV_CATEGORIES = (
    "Complete",
    "High-quality",
    "Medium-quality",
    "Low-quality",
    "Not-determined",
    "Unresolved",
)


def recorded_quality_rows(sample: str, table: Path, status: Path) -> list[dict]:
    """CheckV category counts of the final candidates, one per row of ``decisions.tsv`` (a whole
    candidate, or a CheckV viral region of one, with the class its decision read); not one per CheckV
    parent. Every fixed category gets a row, absent ones are a real 0."""
    state = read_state(status)
    _, records = read_tsv(table, required=["contig_id", "checkv_quality"])
    counts = {name: 0 for name in CHECKV_CATEGORIES}
    # decisions.tsv writes CheckV's class in lower case; count it under CheckV's own spelling.
    spelling = {name.lower(): name for name in CHECKV_CATEGORIES}
    for record in records:
        value = record["checkv_quality"]
        label = spelling.get(value.lower(), value) if value else "Unresolved"
        counts[label] = counts.get(label, 0) + 1
    extra = sorted(label for label in counts if label not in CHECKV_CATEGORIES)
    return [
        {"sample": sample, "checkv_quality": label, "count": counts[label], "state": state}
        for label in [*CHECKV_CATEGORIES, *extra]
    ]


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--samples", type=json.loads, required=True)
    parser.add_argument("--tables", type=Path, nargs="*", required=True)
    parser.add_argument("--statuses", type=Path, nargs="*", required=True)
    parser.add_argument("--outdir", type=Path, required=True)
    args = parser.parse_args()
    rows = [
        row
        for sample, table, status in zip(args.samples, args.tables, args.statuses, strict=True)
        for row in recorded_quality_rows(sample, table, status)
    ]
    publish_counts(
        args.samples,
        rows,
        args.outdir,
        label="checkv_quality",
        count="count",
        inputs=(*args.tables, *args.statuses),
    )


if __name__ == "__main__":
    main()
