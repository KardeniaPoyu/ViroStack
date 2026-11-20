"""Publish catalog-bound columns from the saved quality table."""

import argparse
from pathlib import Path
import sys

import yaml

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "workflow/scripts"))
from lib.feature_products import declared_products  # noqa: E402
from lib.publish_products import publish_features  # noqa: E402
from lib.states import read_state  # noqa: E402
from lib.tables import read_tsv  # noqa: E402


def project(catalog, source, source_status, table, status):
    module = Path(__file__).resolve().parents[1] / "module.yaml"
    fields = declared_products(yaml.safe_load(module.read_text()))["quality"]["fields"]
    _, rows = read_tsv(source, ("contig_id", "checkv_quality", "completeness", "contamination"))
    records = {}
    for row in rows:
        ident = row["contig_id"]
        if not ident or ident in records:
            raise ValueError(f"{source}: empty or duplicate representative ID {ident!r}")
        records[ident] = {field: row.get(field) for field in fields}
    state = read_state(source_status)
    publish_features(catalog, table, status, fields, records, state, source_state=state)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for flag in ("catalog", "source", "source-status", "table", "status"):
        parser.add_argument(f"--{flag}", required=True, type=Path)
    args = parser.parse_args()
    project(args.catalog, args.source, args.source_status, args.table, args.status)


if __name__ == "__main__":
    main()
