"""Existing extension operations owned by this module."""

from __future__ import annotations

import csv
import shutil
import tempfile
from pathlib import Path

from lib.extension_runtime import run, state
from lib.fasta import read_fasta, tool_input


def minced(args):
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".minced-", dir=out) as temporary:
        stage = Path(temporary)
        assembly = tool_input(args.input, stage / "assembly.fna")
        report, arrays = stage / "crisprs.txt", stage / "arrays.gff"
        run(
            [
                "minced",
                "-minNR",
                args.min_repeats,
                "-spacers",
                "-gffFull",
                assembly,
                report,
                arrays,
            ]
        )
        if not report.is_file() or not arrays.is_file():
            raise ValueError("MinCED did not produce its native report and GFF")
        raw_spacers = stage / "crisprs_spacers.fa"
        normalized = stage / "spacers.fna"
        count = 0
        with normalized.open("w") as target:
            if raw_spacers.is_file():
                for line in raw_spacers.read_text().splitlines():
                    if line.startswith(">"):
                        line = ">" + args.sample + "|" + line[1:]
                        count += 1
                    target.write(line + "\n")
        for artifact in (report, arrays, normalized):
            artifact.replace(out / artifact.name)
        if raw_spacers.is_file():
            raw_spacers.replace(out / raw_spacers.name)
        else:
            (out / raw_spacers.name).unlink(missing_ok=True)
    state(out / "status.json", "completed" if count else "no_spacers_detected", spacers=count)


SPACER_BLAST_FIELDS = (
    "qseqid sseqid pident length mismatch gapopen qlen qstart qend sstart send evalue bitscore".split()
)


SPACER_MEASURES = ["spacer_aligned_bases", "spacer_unaligned_bases", "gap_columns", "differences"]


def spacer_measures(row):
    """Spacer bases inside the HSP (query coordinates), gap columns and mismatches + gap columns.

    An HSP column pairs a spacer base with a target base (match or mismatch), or holds a gap in
    one of them. Its query span therefore lacks the gaps in the spacer and its target span the
    gaps in the target: gap columns = 2 * length - query span - target span.
    """
    hit = dict(zip(SPACER_BLAST_FIELDS, row))
    length, mismatch, qlen = int(hit["length"]), int(hit["mismatch"]), int(hit["qlen"])
    query_span = abs(int(hit["qend"]) - int(hit["qstart"])) + 1
    target_span = abs(int(hit["send"]) - int(hit["sstart"])) + 1
    gaps = 2 * length - query_span - target_span
    if query_span > qlen or query_span > length or target_span > length or mismatch + gaps > length:
        raise ValueError(f"Spacer HSP coordinates disagree with its length: {hit['qseqid']} {hit['sseqid']}")
    return {
        "spacer_aligned_bases": query_span,
        "spacer_unaligned_bases": qlen - query_span,
        "gap_columns": gaps,
        "differences": mismatch + gaps,
    }


def filter_spacer_hits(source, destination, min_identity=95, max_mismatch=1):
    """Keep HSPs with identity >= min_identity, at most one spacer base outside the alignment
    (query coordinates, not the gapped HSP length) and at most max_mismatch differences, where a
    difference is a mismatch or a gap column. Threshold values are those of the original protocol."""
    hits = 0
    with open(source) as reader, open(destination, "w") as writer:
        writer.write("\t".join(SPACER_BLAST_FIELDS + SPACER_MEASURES) + "\n")
        for row in csv.reader(reader, delimiter="\t"):
            if len(row) != len(SPACER_BLAST_FIELDS):
                raise ValueError("Unexpected spacer BLAST column count")
            measured = spacer_measures(row)
            if (
                float(row[2]) >= min_identity
                and measured["spacer_unaligned_bases"] <= 1
                and measured["differences"] <= max_mismatch
            ):
                writer.write("\t".join(row + [str(measured[key]) for key in SPACER_MEASURES]) + "\n")
                hits += 1
    return hits


def reference_has_sequences(path):
    """Read the whole reference so malformed records cannot be taken for an empty result."""
    seen = set()
    for name, sequence in read_fasta(path):
        if name in seen or not sequence:
            raise ValueError(f"{path}: duplicate ID or empty sequence for {name}")
        seen.add(name)
    return bool(seen)


def spacer_match(args):
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    combined = out / "spacers.fna"
    with combined.open("wb") as writer:
        for path in args.inputs:
            with open(path, "rb") as reader:
                shutil.copyfileobj(reader, writer)
    raw, filtered = out / "raw.tsv", out / "hits.tsv"
    if not combined.stat().st_size:
        raw.write_text("")
        filtered.write_text("\t".join(SPACER_BLAST_FIELDS + SPACER_MEASURES) + "\n")
        state(out / "status.json", "no_spacers_detected", hits=0)
        return
    # A valid empty reference is a distinct result. Missing or malformed FASTA raises before BLAST.
    if not reference_has_sequences(args.catalog):
        raw.write_text("")
        filtered.write_text("\t".join(SPACER_BLAST_FIELDS + SPACER_MEASURES) + "\n")
        state(
            out / "status.json",
            "empty_candidates",
            hits=0,
            reason="spacers were found but the virus reference has no virus sequence to match them against",
        )
        return
    catalog = tool_input(args.catalog, out / "reference.fna")
    run(["makeblastdb", "-in", catalog, "-dbtype", "nucl", "-out", out / "viral_db"])
    with raw.open("w") as handle:
        run(
            [
                "blastn",
                "-task",
                "blastn-short",
                "-query",
                combined,
                "-db",
                out / "viral_db",
                "-outfmt",
                "6 " + " ".join(SPACER_BLAST_FIELDS),
                "-evalue",
                "1e-3",
                "-max_target_seqs",
                "50",
                "-num_threads",
                args.threads,
            ],
            stdout=handle,
        )
    count = filter_spacer_hits(raw, filtered, args.min_identity, args.max_mismatch)
    state(
        out / "status.json",
        "completed" if count else "no_matches",
        hits=count,
        criteria={
            "min_identity": args.min_identity,
            "max_spacer_unaligned_bases": 1,
            "max_differences": args.max_mismatch,
            "difference": "mismatch or gap column",
            "spacer_coverage": "query coordinates",
        },
        evidence="spacer_sequence_similarity;not_experimental_infection",
    )


EXTENSION_ACTIONS = (
    (3, "minced", "minced"),
    (4, "spacer-match", "spacer_match"),
)
