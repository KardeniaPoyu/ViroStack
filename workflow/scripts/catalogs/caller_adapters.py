"""Normalize caller records. The catalog merge owns membership and support counts."""

import csv
import math
from pathlib import Path

from common import fasta
from lib.candidate_import import candidate_path, read_candidate_import
from lib.content_hash import file_sha256


def fasta_calls(path, args):
    """Already-selected native FASTA in its original record order."""
    return fasta(path)


def select_dvf_scores(path, min_length, min_score, max_pvalue):
    selected = {}
    seen = set()
    with Path(path).open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        columns = reader.fieldnames or []
        if len(columns) != len(set(columns)) or not {"name", "len", "score", "pvalue"} <= set(columns):
            raise ValueError(f"{path}: DeepVirFinder output lacks unique name/len/score/pvalue columns")
        for row in reader:
            if None in row or None in row.values():
                raise ValueError(f"{path}:{reader.line_num}: ragged DeepVirFinder row")
            names = row["name"].split()
            length, score, pvalue = (float(row[key]) for key in ("len", "score", "pvalue"))
            if (
                not names
                or names[0] in seen
                or not length.is_integer()
                or length < 1
                or not all(math.isfinite(value) and 0 <= value <= 1 for value in (score, pvalue))
            ):
                raise ValueError(f"{path}:{reader.line_num}: invalid or repeated DeepVirFinder result")
            name = names[0]
            seen.add(name)
            if length >= min_length and score >= min_score and pvalue <= max_pvalue:
                selected[name] = int(length)
    return selected


def dvf_calls(path, args):
    """Take passing scores, then return their assembly records in assembly order."""
    selected = select_dvf_scores(path, args.min_length, args.min_score, args.max_pvalue)
    retained = []
    for name, description, sequence in fasta(args.assembly):
        if name in selected:
            if selected.pop(name) != len(sequence):
                raise ValueError(f"{path}: DeepVirFinder length differs from assembly for {name}")
            retained.append((name, description, sequence))
    if selected:
        raise ValueError(
            f"{path}: passing DeepVirFinder IDs absent from assembly: {', '.join(sorted(selected)[:5])}"
        )
    return retained


CALLER_ADAPTERS = {
    "vibrant": ("VIBRANT", fasta_calls),
    "virsorter2": ("VirSorter2", fasta_calls),
    "deepvirfinder": ("DeepVirFinder", dvf_calls),
    "genomad": ("geNomad", fasta_calls),
}


def verify_genomad_import(manifest_path, sample, assembly, supplied):
    manifest = read_candidate_import(manifest_path)
    entry = manifest["samples"].get(sample)
    if not entry:
        raise ValueError(f"{manifest_path}: geNomad candidate receipt lacks {sample}")
    if candidate_path(manifest_path, entry) != Path(supplied).resolve():
        raise ValueError(f"{manifest_path}: geNomad FASTA differs from the declared input for {sample}")
    if file_sha256(assembly) != entry["assembly_sha256"] or file_sha256(supplied) != entry["sha256"]:
        raise ValueError(f"{manifest_path}: geNomad input SHA-256 differs for {sample}")
    return {
        "tool_version": manifest["tool_version"],
        "assembly_sha256": entry["assembly_sha256"],
        "sha256": entry["sha256"],
        "state": entry["state"],
    }
