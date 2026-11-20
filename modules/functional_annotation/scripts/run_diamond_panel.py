#!/usr/bin/env python3
"""Run one DIAMOND protein search for a declared database.

The workflow supplies a database prefix and output path. This helper keeps the
command and hit schema identical across curated functional databases while
leaving database readiness to the project configuration and preflight audit.
"""

from __future__ import annotations

import sys as _owner_sys
from pathlib import Path as _OwnerPath

_SOURCE_CONTEXT = (
    _OwnerPath(__file__).resolve().parents[3] / "workflow/scripts/extensions/run_diamond_panel.py"
)
_owner_sys.path.insert(0, str(_SOURCE_CONTEXT.parent))


import argparse
import csv
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory
from pathlib import Path

sys.path.insert(0, str(_SOURCE_CONTEXT.resolve().parents[1]))
from lib.content_hash import file_sha256  # noqa: E402

OUTFMT = [
    "qseqid",
    "sseqid",
    "pident",
    "length",
    "mismatch",
    "gapopen",
    "qstart",
    "qend",
    "sstart",
    "send",
    "evalue",
    "bitscore",
    "qcovhsp",
    "scovhsp",
    "stitle",
]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--query", required=True, type=Path)
    parser.add_argument("--database", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--status", required=True, type=Path)
    parser.add_argument("--database-id", required=True)
    parser.add_argument("--threads", required=True, type=int)
    parser.add_argument("--evalue", type=float, default=1e-5)
    parser.add_argument("--min-id", type=float, default=30.0)
    parser.add_argument("--query-cover", type=float, default=50.0)
    parser.add_argument("--subject-cover", type=float, default=50.0)
    args = parser.parse_args()

    if not args.query.is_file():
        raise SystemExit(f"missing protein query: {args.query}")
    query_sha256 = file_sha256(args.query)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.status.parent.mkdir(parents=True, exist_ok=True)
    search_filter = (
        f"best hit per protein; E-value <= {args.evalue:g}; identity >= {args.min_id:g}%; "
        f"query cover >= {args.query_cover:g}%; subject cover >= {args.subject_cover:g}%"
    )
    if args.query.stat().st_size == 0:
        args.output.write_text("")
        args.status.write_text(
            "database\tquery\tstatus\tsearch_filter\tquery_sha256\n"
            f"{args.database_id}\t{args.query}\tno_query_sequences\t{search_filter}\t{query_sha256}\n"
        )
        return 0
    index = args.database if args.database.suffix == ".dmnd" else Path(f"{args.database}.dmnd")
    if not index.is_file():
        raise SystemExit(f"missing DIAMOND index: {index}")
    diamond = shutil.which("diamond")
    if not diamond:
        raise SystemExit("diamond is not available on PATH")

    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.status.parent.mkdir(parents=True, exist_ok=True)
    command = [
        diamond,
        "blastp",
        "--db",
        str(args.database),
        "--query",
        str(args.query),
        "--outfmt",
        "6",
        *OUTFMT,
        "--threads",
        str(args.threads),
        "--max-target-seqs",
        "1",
        "--evalue",
        str(args.evalue),
        "--id",
        str(args.min_id),
        "--query-cover",
        str(args.query_cover),
        "--subject-cover",
        str(args.subject_cover),
        "--sensitive",
    ]
    with TemporaryDirectory(prefix=".diamond-", dir=args.output.parent) as scratch:
        native = Path(scratch) / args.output.name
        subprocess.run([*command, "--out", str(native)], check=True)
        if not native.is_file():
            raise SystemExit(f"DIAMOND did not create output: {args.output}")
        if file_sha256(args.query) != query_sha256:
            raise SystemExit(f"DIAMOND query changed during the search: {args.query}")
        native.replace(args.output)
    with args.status.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["database", "query", "index", "hit_file", "status", "search_filter", "query_sha256"])
        writer.writerow(
            [args.database_id, args.query, index, args.output, "completed", search_filter, query_sha256]
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
