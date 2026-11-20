"""Check that a feature receipt records the exact retained files a consumer will read."""

from __future__ import annotations

import argparse
import json
import sys
from collections.abc import Collection, Mapping
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from lib.content_hash import file_sha256  # noqa: E402
from lib.contracts import read_json  # noqa: E402
from lib.states import COMPLETED, EMPTY_CANDIDATES, FILTERED_ALL, NO_HITS, write_status  # noqa: E402

USABLE_STATES = (COMPLETED, EMPTY_CANDIDATES, FILTERED_ALL, NO_HITS)


def verify_retained_feature(
    binding: dict, inputs: Mapping[str, str | Path | None], *, required: Collection[str] = ()
) -> None:
    """Verify feature and retained-input hashes without interpreting either table."""
    if not isinstance(binding, dict) or set(binding) != {"files", "table", "status"}:
        raise ValueError("Retained feature binding must provide table, status and file roles")
    files = binding["files"]
    if not isinstance(files, dict) or not files or not set(required) <= files.keys() <= inputs.keys():
        raise ValueError("Retained feature binding contains unknown or missing file roles")
    table, status = (Path(binding[role]) for role in ("table", "status"))
    receipt = read_json(status)
    if (
        not isinstance(receipt, dict)
        or type(receipt.get("output_schema_version")) is not int
        or receipt["output_schema_version"] != 1
        or receipt.get("state") not in USABLE_STATES
    ):
        raise ValueError(f"{status}: no usable typed feature receipt")
    if file_sha256(table) != receipt.get("table_sha256"):
        raise ValueError(f"{table}: feature table digest differs from its receipt")
    digests = receipt.get("retained_files_sha256")
    if not isinstance(digests, dict) or not files.keys() <= digests.keys():
        raise ValueError(f"{status}: feature receipt does not identify the retained input files")
    for role, path in files.items():
        if not inputs[role] or Path(inputs[role]).resolve() != Path(path).resolve():
            raise ValueError(f"{role}: retained feature path differs from the selected input")
        if file_sha256(Path(path)) != digests[role]:
            raise ValueError(f"{path}: retained input digest differs from its feature receipt")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binding", type=json.loads, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    if not isinstance(args.binding, dict) or not isinstance(files := args.binding.get("files"), dict):
        parser.error("Retained feature binding must name the expected file roles")
    verify_retained_feature(args.binding, files)
    protected = {
        Path(path).resolve() for path in (*files.values(), args.binding["table"], args.binding["status"])
    }
    if args.out.resolve() in protected or args.out.is_dir():
        parser.error("Verification marker must be a file separate from all inputs")
    write_status(args.out, COMPLETED, origin="this_run", retained_roles=sorted(files))


if __name__ == "__main__":
    main()
