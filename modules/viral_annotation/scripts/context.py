"""Prepare checked native VirSorter2 context separately from discovery selection."""

import sys as _owner_sys
from pathlib import Path as _OwnerPath

_SOURCE_CONTEXT = _OwnerPath(__file__).resolve().parents[3] / "workflow/scripts/annotation/context.py"
_owner_sys.path.insert(0, str(_SOURCE_CONTEXT.parent))


import argparse, sys
from pathlib import Path

sys.path.insert(0, str(_SOURCE_CONTEXT.resolve().parents[1] / "catalogs"))
from common import attempt, copy, copy_fasta, fasta, run, table, write_fasta, status


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--input", required=True)
    p.add_argument("--database", required=True)
    p.add_argument("--output", required=True)
    p.add_argument("--work", required=True)
    p.add_argument("--log", required=True)
    p.add_argument("--threads", type=int, default=8)
    p.add_argument("--min-length", type=int, default=1500)
    a = p.parse_args()
    out = Path(a.output)
    out.mkdir(parents=True, exist_ok=True)
    if not fasta(a.input):
        write_fasta(out / "context.fna", [])
        (out / "affi.tab").write_text("")
        status(out / "status.json", "empty_candidates")
        return
    work = attempt(a.work)
    query = work / "query.fna"
    copy_fasta(a.input, query)
    native = work / "native"
    runner = _SOURCE_CONTEXT.resolve().parents[1] / "catalogs/run_virsorter_checked.py"
    run(
        [
            sys.executable,
            runner,
            "--workdir",
            native,
            "--input",
            query,
            "--min-length",
            a.min_length,
            "--jobs",
            a.threads,
            "--db-dir",
            a.database,
            "--prep-for-dramv",
            "--keep-original-seq",
        ],
        a.log,
    )
    copy(native / "for-dramv/final-viral-combined-for-dramv.fa", out / "context.fna")
    copy(native / "for-dramv/viral-affi-contigs-for-dramv.tab", out / "affi.tab")
    copy(native.parent / (native.name + ".checked-state") / "success.json", out / "status.json")


if __name__ == "__main__":
    main()
