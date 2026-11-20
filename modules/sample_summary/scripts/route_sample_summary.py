"""Produce the merged sample features and preserve existing table views."""

import argparse
import json
import sys
import tempfile
from pathlib import Path

from merge_sample_features import merge_sample_features

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / "workflow/scripts"))

from lib.content_hash import file_sha256  # noqa: E402
from sample_summary import build  # noqa: E402


def main(argv=None):
    parser = argparse.ArgumentParser(add_help=False, allow_abbrev=False)
    parser.add_argument("--products", type=json.loads, required=True)
    parser.add_argument("--legacy-views", type=json.loads, required=True)
    routing, remaining = parser.parse_known_args(argv)
    args = build.parse_arguments(remaining)
    build.check_arguments(args)
    if not routing.legacy_views.keys() <= set(args.tables):
        raise ValueError("Legacy sample views must match requested output tables")

    # Keep unmigrated compatibility tables in their old writer. Stage those results
    # alongside the new table so the merger validates its inputs before publication.
    out = Path(args.output)
    out.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".sample-compatibility-", dir=out) as temp:
        old_tables = [table for table in args.tables if table not in routing.legacy_views]
        build.build_tables(argparse.Namespace(**(vars(args) | {"output": temp, "tables": old_tables})))
        paths = {name: Path(temp) / f"{name}.tsv" for name in old_tables}
        passthrough = {name: {"path": str(path), "sha256": file_sha256(path)} for name, path in paths.items()}
        merge_sample_features(
            json.loads(args.samples),
            routing.products,
            out,
            legacy={
                "views": routing.legacy_views,
                "passthrough": passthrough,
                "skipped": json.loads(args.skipped),
            },
        )


if __name__ == "__main__":
    main()
