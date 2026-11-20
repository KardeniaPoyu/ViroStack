"""Existing extension operations owned by this module."""

from __future__ import annotations

import hashlib
import tempfile
from pathlib import Path

from lib.extension_runtime import require, run, state
from lib.fasta import tool_input


def manifest(args):
    records = []
    for path in args.inputs:
        p = Path(path)
        if not p.is_file():
            raise ValueError("Missing selected module result: " + str(p))
        records.append(
            {"path": str(p), "size": p.stat().st_size, "sha256": hashlib.sha256(p.read_bytes()).hexdigest()}
        )
    state(args.out, "completed", files=records)


def resfinder(args):
    for suffix in ("nhr", "nin", "nsq"):
        require(f"{args.database}.{suffix}")
    with tempfile.TemporaryDirectory(prefix="resfinder-") as stage:
        query = tool_input(args.input, Path(stage) / "catalog.fna")
        run(
            [
                "blastn",
                "-query",
                query,
                "-db",
                args.database,
                "-out",
                args.out,
                "-outfmt",
                "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qcovs",
                "-evalue",
                "1e-5",
                "-num_threads",
                args.threads,
            ]
        )


EXTENSION_ACTIONS = (
    (6, "manifest", "manifest"),
    (9, "resfinder", "resfinder"),
)
