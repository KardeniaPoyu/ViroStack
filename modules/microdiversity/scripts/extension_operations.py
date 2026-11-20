"""Existing extension operations owned by this module."""

from __future__ import annotations

from pathlib import Path

from lib.extension_runtime import run, state
from lib.fasta import copy_fasta


def bowtie_index(args):
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    prefix = out / "catalog"
    run(["bowtie2-build", "--threads", args.threads, args.input, prefix])
    suffixes = [".1", ".2", ".3", ".4", ".rev.1", ".rev.2"]
    files = None
    for extension in (".bt2", ".bt2l"):
        candidates = [Path(str(prefix) + suffix + extension) for suffix in suffixes]
        if all(path.is_file() and path.stat().st_size for path in candidates):
            files = candidates
            break
    if files is None:
        raise ValueError("Bowtie2 did not produce all six small or large index files")
    state(
        out / "index.json",
        "completed",
        prefix=str(prefix),
        files=[{"path": str(path), "size": path.stat().st_size} for path in files],
    )


def stage_fasta(args):
    copy_fasta(args.input, args.out)


EXTENSION_ACTIONS = (
    (7, "bowtie-index", "bowtie_index"),
    (8, "stage-fasta", "stage_fasta"),
)
