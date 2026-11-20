"""Publish catalog-bound columns from the saved quality table."""

import argparse
import tempfile
from pathlib import Path
import sys

import yaml

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "workflow/scripts"))
from control.identity import atomic_json  # noqa: E402
from lib.content_hash import file_sha256  # noqa: E402
from lib.contracts import read_json  # noqa: E402
from lib.feature_products import declared_products  # noqa: E402
from lib.publish_products import publish_features  # noqa: E402
from lib.retained_projection import retain_projection  # noqa: E402
from lib.states import read_state  # noqa: E402


def project(catalog, source, source_status, table, status, *, fixed_fields=None, regions=None):
    if fixed_fields is None:
        module = Path(__file__).resolve().parents[1] / "module.yaml"
        fixed_fields = declared_products(yaml.safe_load(module.read_text()))["quality"]["fields"]
    fields, records, evidence = retain_projection(
        source, fixed_fields, id_column="contig_id", prefix="checkv_", reserved={"checkv_state"}
    )
    state = read_state(source_status)
    evidence["retained_files_sha256"] = {"quality": evidence["retained_source_sha256"]}
    if regions is not None:
        evidence["retained_files_sha256"]["regions"] = file_sha256(regions)
    table, status = Path(table), Path(status)
    protected = {
        Path(path).resolve() for path in (catalog, source, source_status, regions) if path is not None
    }
    outputs = {table.resolve(), status.resolve()}
    if len(outputs) != 2 or outputs & protected:
        raise ValueError("Quality projections require two distinct output paths separate from their inputs")
    table.parent.mkdir(parents=True, exist_ok=True)
    status.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".retained-quality-", dir=table.parent) as work:
        staged = Path(work)
        saved_table, receipt = staged / "table.tsv", staged / "status.json"
        publish_features(catalog, saved_table, receipt, fields, records, state, source_state=state)
        atomic_json(receipt, {**read_json(receipt), **evidence})
        saved_table.replace(table)
        receipt.replace(status)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for flag in ("catalog", "source", "source-status", "table", "status"):
        parser.add_argument(f"--{flag}", required=True, type=Path)
    parser.add_argument("--regions", type=Path)
    args = parser.parse_args()
    project(args.catalog, args.source, args.source_status, args.table, args.status, regions=args.regions)


if __name__ == "__main__":
    main()
