"""Receipts that bind a saved table without interpreting its contents."""

from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from lib.content_hash import file_sha256  # noqa: E402
from lib.contracts import inside, read_fields, read_json, schema_registry  # noqa: E402
from lib.states import COMPLETED, write_status  # noqa: E402

RECEIPT_SUFFIX = ".table.json"
SCHEMAS = Path(__file__).resolve().parents[3] / "schemas"


def companion_table(receipt: Path | str) -> Path:
    """Resolve the declared address of a native table's companion receipt."""
    receipt = Path(receipt)
    if not receipt.name.endswith(RECEIPT_SUFFIX):
        raise ValueError(f"{receipt}: companion receipt must end in {RECEIPT_SUFFIX}")
    name = receipt.name.removesuffix(RECEIPT_SUFFIX)
    if not name or not name.endswith(".tsv"):
        raise ValueError(f"{receipt}: companion receipt must name a TSV")
    return receipt.with_name(name)


def saved_table_binding(receipt: Path | str, kind: str) -> tuple[Path, str]:
    """Read exact table identity and resolve its historical path within the saved directory."""
    receipt = Path(receipt).resolve()
    record = read_json(receipt)
    schema = schema_registry(SCHEMAS)["status@1"]
    fields = read_fields(record, schema["fields"], receipt, allow_extra=True)
    if fields["state"] != COMPLETED or record.get("table_kind") != kind:
        raise ValueError(f"{receipt}: expected a completed {kind} table receipt")
    table = inside(receipt.parent, record.get("file"))
    digest = record.get("file_sha256")
    if table == receipt or not isinstance(digest, str) or not re.fullmatch(r"[0-9a-f]{64}", digest):
        raise ValueError(f"{receipt}: invalid saved table identity")
    return table, digest


def publish_saved_table(table: Path, receipt: Path, kind: str) -> None:
    """Publish a status for a native TSV after the table exists."""
    if companion_table(receipt).resolve() != table.resolve() or receipt.resolve() == table.resolve():
        raise ValueError("Native table and its companion receipt do not match")
    write_status(
        receipt,
        COMPLETED,
        origin="this_run",
        table_kind=kind,
        file=table.name,
        file_sha256=file_sha256(table),
    )


def verify_saved_table(table: Path, receipt: Path, kind: str, out: Path) -> None:
    """Verify the selected table's bytes, then write a separate work marker."""
    expected, digest = saved_table_binding(receipt, kind)
    if expected != table.resolve():
        raise ValueError(f"{table}: planned path differs from the saved table receipt")
    if out.is_dir() or out.resolve() in {expected, receipt.resolve()}:
        raise ValueError("Verification marker must be separate from the retained table and receipt")
    if file_sha256(table) != digest:
        raise ValueError(f"{table}: saved table digest differs from its receipt")
    write_status(out, COMPLETED, origin="this_run", table_kind=kind, file_sha256=digest)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("publish", "verify"))
    parser.add_argument("--table", type=Path, required=True)
    parser.add_argument("--receipt", type=Path, required=True)
    parser.add_argument("--kind", required=True)
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    if args.mode == "publish" and args.out is None:
        publish_saved_table(args.table, args.receipt, args.kind)
    elif args.mode == "verify" and args.out is not None:
        verify_saved_table(args.table, args.receipt, args.kind, args.out)
    else:
        parser.error("--out is required for verify and unused for publish")


if __name__ == "__main__":
    main()
