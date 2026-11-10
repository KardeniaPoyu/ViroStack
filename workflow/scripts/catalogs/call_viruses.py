"""Isolated native viral-caller attempts; missing outputs never mean no hits."""

from __future__ import annotations
import argparse, csv, json, sys
from pathlib import Path
from common import attempt, copy, fasta, run, status, table, write_fasta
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
    p.add_argument("--settings", default="{}")
    a = p.parse_args()
    settings = json.loads(a.settings)
    records = fasta(a.input)
    if not records:
        if a.tool == "deepvirfinder":
            table(a.output, ["name", "len", "score", "pvalue"], [])
        else:
            write_fasta(a.output, [])
        status(a.status, "no_candidates", reason="empty_input", tool=a.tool)
        return
    work = attempt(a.work)
    query = work / "query.fna"
    copy(a.input, query)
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
        count = validate(work, str(settings.get("vibrant_version", "1.2.1")), staged)
        copy(staged, a.output)
    elif a.tool == "virsorter2":
        native = work / "native"
        run(
            [
                sys.executable,
                Path(__file__).with_name("run_virsorter_checked.py"),
                "--workdir",
                native,
                "--input",
                query,
                "--min-length",
                settings.get("virsorter2_min_length_bp", 1500),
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
        minimum = int(settings.get("deepvirfinder_min_length_bp", 2000))
        if minimum < 2000:
            raise ValueError("PyTorch DeepVirFinder protocol requires at least 2000 bp")
        if not a.script or not a.models:
            raise ValueError("DeepVirFinder requires explicit PyTorch script and models")
        if not any(len(r[2]) >= minimum for r in records):
            table(a.output, ["name", "len", "score", "pvalue"], [])
            status(a.status, "no_candidates", reason="no_sequences_above_min_length", tool=a.tool)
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
                settings.get("deepvirfinder_batch_size", 200),
            ],
            a.log,
        )
        predictions = list(native.glob("*dvfpred.txt"))
        if len(predictions) != 1:
            raise ValueError("Expected exactly one native DeepVirFinder prediction table")
        copy(predictions[0], a.output)
        with Path(a.output).open() as h:
            reader = csv.DictReader(h, delimiter="\t")
            if not {"name", "len", "score", "pvalue"}.issubset(reader.fieldnames or []):
                raise ValueError("Malformed DeepVirFinder predictions")
            count = sum(1 for _ in reader)
    status(
        a.status, "succeeded" if count else "no_candidates", tool=a.tool, records=count, native_work=str(work)
    )


if __name__ == "__main__":
    main()
