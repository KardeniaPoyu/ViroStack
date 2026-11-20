"""Publish reproducible typed projections of already computed results."""

import csv
import tempfile
from pathlib import Path

from lib.content_hash import file_sha256
from lib.fasta import read_fasta
from lib.feature_products import UNAVAILABLE, field_specs, valid_cell
from lib.states import COMPLETED, EMPTY_CANDIDATES, PUBLIC, write_status


def scalar_cell(value):
    if value is None:
        return ""
    if type(value) is bool:
        return str(value).lower()
    if type(value) in {int, float, str}:
        return str(value)
    raise ValueError(f"Feature data must be scalar, received {type(value).__name__}")


def publish_features(catalog, table, status, fields, records, state, *, source_state=None):
    """Publish catalog-bound columns in catalog order, keeping absent values absent."""
    catalog, table, status = map(Path, (catalog, table, status))
    fields = field_specs(fields)
    ids = [ident for ident, _sequence in read_fasta(catalog)]
    known = set(ids)
    if len(known) != len(ids):
        raise ValueError(f"{catalog}: duplicate catalog identifier")
    if not isinstance(records, dict) or not records.keys() <= known:
        raise ValueError("Feature records must be keyed by the selected catalog")
    if state not in {COMPLETED, *UNAVAILABLE} or (state == EMPTY_CANDIDATES) != (not ids):
        raise ValueError("Feature state disagrees with the catalog")
    if state in UNAVAILABLE and records:
        raise ValueError("An unavailable feature product cannot publish records")
    if source_state is not None and source_state not in PUBLIC:
        raise ValueError("The producer state must use the public vocabulary")
    evidence = {} if source_state is None else {"source_state": source_state}
    observed_fields = {}
    for ident, record in records.items():
        if not isinstance(record, dict):
            raise ValueError(f"{ident}: feature record must be a mapping")
        observed_fields[ident] = [
            field for field, value in record.items() if field in fields and value is not None
        ]
    evidence["observed_fields"] = observed_fields
    if table.resolve() == status.resolve():
        raise ValueError("Feature table and status must be different files")

    table.parent.mkdir(parents=True, exist_ok=True)
    status.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".typed-product-", dir=table.parent) as temporary:
        staging = Path(temporary)
        rows = staging / "table.tsv"
        with rows.open("w", newline="", encoding="utf-8") as handle:
            writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
            writer.writerow(["votu", *fields])
            for ident in ids:
                if ident not in records:
                    continue
                row = []
                for column, spec in fields.items():
                    value = scalar_cell(records[ident].get(column))
                    if not valid_cell(value, spec["type"]):
                        raise ValueError(f"{ident}: invalid {column} feature value {value!r}")
                    row.append(value)
                writer.writerow([ident, *row])
        receipt = staging / "status.json"
        write_status(
            receipt,
            state,
            origin="this_run",
            table_sha256=file_sha256(rows),
            catalog_sha256=file_sha256(catalog),
            **evidence,
        )
        rows.replace(table)
        receipt.replace(status)
