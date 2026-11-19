"""Sequence-hash union of selected callers; retain caller and sequence provenance.

Candidates are unioned by exact sequence, and ``source_tools`` (the support the selection reads) counts
the tools that called that exact sequence. Each call is also placed on its assembly contig, so that a
caller-trimmed region and a whole-contig call of the same contig can be seen to share support
(``overlap_tool_count``); that column is reported, not used for selection.
"""

from __future__ import annotations
import argparse
from collections import OrderedDict
import csv
import hashlib
from pathlib import Path
import re
from common import fasta, open_fasta, table, write_fasta, status

# How each caller names a call taken from a part of a contig (the whole contig keeps its own ID):
# VIBRANT 1.2.1 `CONTIG_fragment_N`; VirSorter2 2.2 `CONTIG||full`, `CONTIG||lt2gene`, `CONTIG||N_partial`
# (a `full` call can be trimmed at either end). DeepVirFinder scores whole contigs.
CALL_PARENT = {
    "VIBRANT": re.compile(r"(?P<parent>.+)_fragment_\d+"),
    "VirSorter2": re.compile(r"(?P<parent>.+)\|\|(?:full|lt2gene|\d+_partial)"),
}
PROVENANCE_FIELDS = [
    "candidate_id",
    "source_tools",
    "source_ids",
    "length",
    "sequence_sha256",
    "source_descriptions",
    "parent_id",
    "region_start",
    "region_end",
    "exact_tool_count",
    "overlap_tool_count",
    "overlap_tools",
]


def selected_dvf(path, min_length, min_score, max_pvalue):
    selected = set()
    with Path(path).open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not {"name", "len", "score", "pvalue"}.issubset(reader.fieldnames or []):
            raise ValueError("DeepVirFinder output lacks name/len/score/pvalue")
        for row in reader:
            if (
                int(float(row["len"])) >= min_length
                and float(row["score"]) >= min_score
                and float(row["pvalue"]) <= max_pvalue
            ):
                selected.add(row["name"].split()[0])
    return selected


def fasta_source(path, args):
    """Read a candidate FASTA that has already been selected by its caller."""
    return path, None


def dvf_source(path, args):
    """Read the selected assembly records from a DeepVirFinder score table."""
    return args.assembly, selected_dvf(path, args.min_length, args.min_score, args.max_pvalue)


# The order preserves candidate IDs and source columns even when named inputs are supplied out of order.
CALLER_ADAPTERS = {
    "vibrant": ("VIBRANT", fasta_source),
    "virsorter2": ("VirSorter2", fasta_source),
    "deepvirfinder": ("DeepVirFinder", dvf_source),
    "genomad": ("geNomad", fasta_source),
}


def caller_sources(parser, args):
    """Resolve either CLI form into the same ordered set of merger inputs."""
    paths = {
        "vibrant": args.vibrant,
        "virsorter2": args.virsorter2,
        "deepvirfinder": args.dvf_predictions,
    }
    if args.caller:
        if any(paths.values()):
            parser.error("--caller cannot be combined with legacy caller flags")
        paths = {}
        for value in args.caller:
            name, _, path = value.partition("=")
            if not name or not path:
                parser.error("--caller requires NAME=PATH")
            if name not in CALLER_ADAPTERS:
                parser.error(f"unknown caller {name!r}; choose from {', '.join(CALLER_ADAPTERS)}")
            if name in paths:
                parser.error(f"caller listed twice: {name}")
            paths[name] = path
    sources = [
        (tool, *read(paths[name], args)) for name, (tool, read) in CALLER_ADAPTERS.items() if paths.get(name)
    ]
    if not sources:
        parser.error("Select at least one caller")
    return sources


def merge(sources):
    records = OrderedDict()
    for tool, path, wanted in sources:
        for identifier, description, sequence in fasta(path):
            if wanted is not None and identifier not in wanted:
                continue
            digest = hashlib.sha256(sequence.encode()).hexdigest()
            row = records.setdefault(
                digest, {"sequence": sequence, "tools": [], "ids": [], "descriptions": []}
            )
            if tool not in row["tools"]:
                row["tools"].append(tool)
            row["ids"].append(f"{tool}:{identifier}")
            row["descriptions"].append(f"{tool}:{description}")
            row.setdefault("calls", []).append((tool, identifier))
    return records


def parent_names(tool, identifier):
    """Assembly IDs a call can come from, most specific first: its own ID, then the caller's parent."""
    names = [identifier]
    pattern = CALL_PARENT.get(tool)
    match = pattern.fullmatch(identifier) if pattern else None
    if match:
        names.append(match["parent"])
    return names


def contigs(path, wanted):
    """Upper-case sequences of the wanted assembly IDs, read in one pass (the assembly can be large)."""
    found = {}
    seen = set()
    name = None
    parts = []

    def keep():
        if name in wanted:
            found[name] = "".join(parts).upper()

    with open_fasta(path) as handle:
        for raw in handle:
            line = raw.strip()
            if line.startswith(">"):
                if name is not None:
                    keep()
                name = line[1:].split()[0] if line[1:].strip() else ""
                if not name or name in seen:
                    raise ValueError(f"Empty or duplicate FASTA ID in the assembly: {path}")
                seen.add(name)
                parts = []
            elif line and name is not None:
                parts.append(line)
    if name is not None:
        keep()
    return found


def locate(sequence, parents):
    """(parent, start, end) of the one place the sequence occurs (1-based, inclusive), and the outcome."""
    outcome = "parent_not_in_assembly"
    for parent, contig in parents:
        start = contig.find(sequence)
        if start < 0:
            outcome = "sequence_not_in_parent"
        elif contig.find(sequence, start + 1) >= 0:
            outcome = "ambiguous_in_parent"
        else:
            return (parent, start + 1, start + len(sequence)), "located"
    return None, outcome


def overlap_support(records, assembly):
    """Place every call on its assembly contig and count, per candidate, the tools whose calls overlap
    it there by at least 1 bp (its own tools included). Adds ``locations`` and ``overlap_tools`` (None
    when no call of the candidate could be placed) to each record; returns the outcome counts."""
    wanted = {name for r in records.values() for tool, i in r["calls"] for name in parent_names(tool, i)}
    sequences = contigs(assembly, wanted)
    outcomes = {
        "located": 0,
        "parent_not_in_assembly": 0,
        "sequence_not_in_parent": 0,
        "ambiguous_in_parent": 0,
    }
    calls = {}
    for record in records.values():
        record["locations"] = []
        for tool, identifier in record["calls"]:
            parents = [(n, sequences[n]) for n in parent_names(tool, identifier) if n in sequences]
            location, outcome = locate(record["sequence"], parents)
            outcomes[outcome] += 1
            if location is not None:
                calls.setdefault(location[0], []).append((location[1], location[2], tool))
                if location not in record["locations"]:
                    record["locations"].append(location)
    order = []
    for record in records.values():
        order += [tool for tool in record["tools"] if tool not in order]
    for record in records.values():
        if not record["locations"]:
            record["overlap_tools"] = None
            continue
        tools = set(record["tools"])
        for parent, start, end in record["locations"]:
            tools |= {tool for s, e, tool in calls[parent] if s <= end and start <= e}
        record["overlap_tools"] = [tool for tool in order if tool in tools]
    return outcomes


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--vibrant")
    p.add_argument("--virsorter2")
    p.add_argument("--assembly", required=True, help="the contigs the callers read")
    p.add_argument("--dvf-predictions")
    p.add_argument(
        "--caller",
        action="append",
        metavar="NAME=PATH",
        help="candidate FASTA (vibrant, virsorter2, genomad) or score TSV (deepvirfinder); repeat for each caller",
    )
    p.add_argument("--min-length", type=int, default=2000)
    p.add_argument("--min-score", type=float, default=0.7)
    p.add_argument("--max-pvalue", type=float, default=0.05)
    p.add_argument("--output-fasta", required=True)
    p.add_argument("--provenance", required=True)
    p.add_argument("--status", required=True)
    a = p.parse_args()
    sources = caller_sources(p, a)
    records = merge(sources)
    outcomes = overlap_support(records, a.assembly)
    seqs, rows = [], []
    for index, (digest, record) in enumerate(records.items(), 1):
        identifier = f"viral_candidate_{index:08d}_{digest[:16]}"
        seqs.append((identifier, record["sequence"]))
        located = record["overlap_tools"] is not None
        rows.append(
            dict(
                candidate_id=identifier,
                source_tools=",".join(record["tools"]),
                source_ids=";".join(record["ids"]),
                length=len(record["sequence"]),
                sequence_sha256=digest,
                source_descriptions=";".join(record["descriptions"]),
                parent_id=";".join(contig for contig, _, _ in record["locations"]) if located else "NA",
                region_start=";".join(str(s) for _, s, _ in record["locations"]) if located else "NA",
                region_end=";".join(str(e) for _, _, e in record["locations"]) if located else "NA",
                exact_tool_count=len(record["tools"]),
                overlap_tool_count=len(record["overlap_tools"]) if located else "NA",
                overlap_tools=",".join(record["overlap_tools"]) if located else "NA",
            )
        )
    write_fasta(a.output_fasta, seqs)
    table(a.provenance, PROVENANCE_FIELDS, rows)
    status(
        a.status,
        "succeeded" if rows else "no_candidates",
        candidate_count=len(rows),
        tools=[s[0] for s in sources],
        call_locations=outcomes,
        candidates_without_location=sum(row["overlap_tool_count"] == "NA" for row in rows),
        candidates_with_more_overlap_than_exact_support=sum(
            row["overlap_tool_count"] != "NA" and row["overlap_tool_count"] > row["exact_tool_count"]
            for row in rows
        ),
    )


if __name__ == "__main__":
    main()
