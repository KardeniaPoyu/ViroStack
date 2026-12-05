"""Isolated native viral-caller attempts; missing outputs never mean no hits."""

from __future__ import annotations

import sys as _owner_sys
from pathlib import Path as _OwnerPath

_SOURCE_CONTEXT = _OwnerPath(__file__).resolve().parents[3] / "workflow/scripts/catalogs/call_viruses.py"
_owner_sys.path.insert(0, str(_SOURCE_CONTEXT.parent))

import argparse, csv, json, sys
from pathlib import Path
from common import attempt, copy, copy_fasta, fasta, run, status, table, write_fasta
from validate_dvf import validate as validate_dvf
from validate_vibrant import validate


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--tool", required=True, choices=["vibrant", "virsorter2", "deepvirfinder"])
    p.add_argument("--input", required=True)
    p.add_argument("--database", default="")
    p.add_argument("--models", default="")
    p.add_argument("--script", default="")
    p.add_argument("--output", required=True)
    p.add_argument("--status", required=True)
    p.add_argument("--work", required=True)
    p.add_argument("--log", required=True)
    p.add_argument("--threads", type=int, required=True)
    p.add_argument("--settings", required=True)
    a = p.parse_args()
    settings = json.loads(a.settings)
    records = fasta(a.input)
    if not records:
        if a.tool == "deepvirfinder":
            table(a.output, ["name", "len", "score", "pvalue"], [])
        else:
            write_fasta(a.output, [])
        status(a.status, "empty_candidates", reason="empty_input", tool=a.tool)
        return
    work = attempt(a.work)
    query = work / "query.fna"
    copy_fasta(a.input, query)
    if a.tool == "vibrant":
        command = ["VIBRANT_run.py", "-i", query, "-t", a.threads, "-d", a.database]
        if a.models:
            command += ["-m", a.models]
        run(command, a.log, cwd=work)
        candidates = list(work.glob("VIBRANT_*/VIBRANT_phages_*/*phages_combined.fna"))
        if len(candidates) > 1:
            raise ValueError("Ambiguous VIBRANT candidate output")
        staged = work / "exported.fna"
        if candidates:
            copy(candidates[0], staged)
        else:
            write_fasta(staged, [])
        count = validate(work, str(settings["vibrant_version"]), staged)
        copy(staged, a.output)
    elif a.tool == "virsorter2":
        native = work / "native"
        run(
            [
                sys.executable,
                _SOURCE_CONTEXT.with_name("run_virsorter_checked.py"),
                "--workdir",
                native,
                "--input",
                query,
                "--min-length",
                settings["virsorter2_min_length_bp"],
                "--jobs",
                a.threads,
                "--db-dir",
                a.database,
            ],
            a.log,
        )
        scores = native / "final-viral-score.tsv"
        if not scores.is_file():
            raise ValueError("VirSorter2 completed without score table")
        with scores.open() as h:
            reader = csv.DictReader(h, delimiter="\t")
            if not reader.fieldnames:
                raise ValueError("VirSorter2 score table has no header")
            rows = list(reader)
        candidate = native / "final-viral-combined.fa"
        if not candidate.is_file():
            if rows:
                raise ValueError("VirSorter2 scored sequences but candidate FASTA is missing")
            write_fasta(candidate, [])
        count = len(fasta(candidate))
        copy(candidate, a.output)
        copy(scores, Path(a.output).with_suffix(".scores.tsv"))
    else:
        minimum = int(settings["deepvirfinder_min_length_bp"])
        if minimum < 2000:
            raise ValueError("PyTorch DeepVirFinder protocol requires at least 2000 bp")
        if not a.script or not a.models:
            raise ValueError("DeepVirFinder requires explicit PyTorch script and models")
        if int(settings["deepvirfinder_batch_size"]) < a.threads:
            # The script hands out one batch at a time, so workers beyond the batch size stay idle.
            raise ValueError(
                f"deepvirfinder_batch_size ({settings['deepvirfinder_batch_size']}) must be at least the "
                f"rule's threads ({a.threads}); raise the batch size or lower the threads"
            )
        if not any(len(r[2]) >= minimum for r in records):
            table(a.output, ["name", "len", "score", "pvalue"], [])
            status(a.status, "empty_candidates", reason="no_sequences_above_min_length", tool=a.tool)
            return
        native = work / "predictions"
        native.mkdir()
        run(
            [
                sys.executable,
                a.script,
                "-i",
                query,
                "-o",
                native,
                "-m",
                a.models,
                "-l",
                minimum,
                "-c",
                a.threads,
                "--batch-size",
                settings["deepvirfinder_batch_size"],
            ],
            a.log,
        )
        predictions = list(native.glob("*dvfpred.txt"))
        if len(predictions) != 1:
            raise ValueError("Expected exactly one native DeepVirFinder prediction table")
        count = validate_dvf(predictions[0], query, minimum)
        copy(predictions[0], a.output)
    status(
        a.status,
        "completed" if count else "empty_candidates",
        tool=a.tool,
        records=count,
        native_work=str(work),
    )


if __name__ == "__main__":
    main()
