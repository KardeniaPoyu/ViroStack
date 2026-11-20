"""Publish sample features from existing read-QC reports and states."""

from __future__ import annotations

import argparse
import json
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "workflow/scripts"))
from lib.content_hash import file_sha256  # noqa: E402
from lib.contracts import schema_registry, validate_product  # noqa: E402
from lib.states import COMPLETED, read_state, write_status  # noqa: E402
from lib.tables import write_tsv  # noqa: E402

FEATURES = [
    {"name": "reads_before", "type": "integer", "unit": "reads", "nullable": False},
    {"name": "reads_after", "type": "integer", "unit": "reads", "nullable": False},
    {"name": "retention_percent", "type": "number", "unit": "percent", "nullable": True},
    {"name": "q20_percent", "type": "number", "unit": "percent", "nullable": True},
    {"name": "q30_percent", "type": "number", "unit": "percent", "nullable": True},
    {"name": "gc_percent", "type": "number", "unit": "percent", "nullable": True},
    {"name": "state", "type": "string", "unit": "state", "nullable": False},
]
FIELDS = ("sample_id", *(field["name"] for field in FEATURES))


def _fastp_value(record: dict, path: Path, section: str, key: str) -> float:
    try:
        return record["summary"][section][key]
    except KeyError as exc:
        raise ValueError(f"{path}: fastp summary.{section}.{key} is missing") from exc


def qc_measurements(sample: str, report: Path, status: Path) -> dict[str, int | float | str | None]:
    """Keep the historical counts, after-filtering percentages and missing ratios."""
    record = json.loads(report.read_text(encoding="utf-8"))
    before = int(_fastp_value(record, report, "before_filtering", "total_reads"))
    after = int(_fastp_value(record, report, "after_filtering", "total_reads"))
    row = {"sample_id": sample, "reads_before": before, "reads_after": after}
    row["retention_percent"] = 100 * after / before if before else None
    for name, key in (("q20_percent", "q20_rate"), ("q30_percent", "q30_rate"), ("gc_percent", "gc_content")):
        row[name] = 100 * float(_fastp_value(record, report, "after_filtering", key)) if after else None
    row["state"] = read_state(status)
    return row


def publish_qc_features(samples: list[str], reports: list[Path], statuses: list[Path], outdir: Path) -> None:
    """Write the ordered feature table, then publish its content-bound status."""
    if (
        not isinstance(samples, list)
        or any(not isinstance(sample, str) or not sample.strip() for sample in samples)
        or len(samples) != len(set(samples))
    ):
        raise ValueError("Samples must be an ordered list of distinct nonempty IDs")
    if len(reports) != len(samples) or len(statuses) != len(samples):
        raise ValueError("Provide one QC report and one status for each sample")
    table = outdir / "sample_features.tsv"
    status = outdir / "sample_features.status.json"
    protected = {path.resolve() for path in (*reports, *statuses)}
    if any(path.is_dir() or path.resolve() in protected for path in (table, status)):
        raise ValueError("QC feature outputs must be files separate from the inputs")
    rows = [
        qc_measurements(sample, report, receipt)
        for sample, report, receipt in zip(samples, reports, statuses, strict=True)
    ]
    schema = schema_registry(ROOT / "schemas")["sample_features@1"]
    outdir.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".qc-features-", dir=outdir) as work:
        staged_table = Path(work) / table.name
        staged_status = Path(work) / status.name
        write_tsv(staged_table, rows, FIELDS)
        validate_product(staged_table, schema, columns=FEATURES)
        write_status(
            staged_status,
            COMPLETED,
            origin="this_run",
            sample_ids=samples,
            columns=FEATURES,
            table_sha256=file_sha256(staged_table),
        )
        staged_table.replace(table)
        staged_status.replace(status)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--samples", type=json.loads, required=True)
    parser.add_argument("--reports", type=Path, nargs="*", required=True)
    parser.add_argument("--statuses", type=Path, nargs="*", required=True)
    parser.add_argument("--outdir", type=Path, required=True)
    args = parser.parse_args()
    publish_qc_features(args.samples, args.reports, args.statuses, args.outdir)


if __name__ == "__main__":
    main()
