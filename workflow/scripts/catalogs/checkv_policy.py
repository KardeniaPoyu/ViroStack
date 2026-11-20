#!/usr/bin/env python3
"""Build auditable community, genome-quality, and uncertain viral candidate tiers."""

from __future__ import annotations
import argparse, csv
from pathlib import Path

RANK = {"not-determined": 0, "low-quality": 1, "medium-quality": 2, "high-quality": 3, "complete": 4}


def rows(path):
    with Path(path).open(encoding="utf-8", newline="") as h:
        return list(csv.DictReader(h, delimiter="\t"))


def norm(value):
    return (value or "").strip().lower()


def number(value, default=0.0):
    try:
        return float(value)
    except (TypeError, ValueError):
        return default


def is_number(value):
    try:
        return float(value) == float(value)
    except (TypeError, ValueError):
        return False


def fasta(path):
    name = None
    seq = []
    with Path(path).open(encoding="utf-8") as h:
        for raw in h:
            line = raw.strip()
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(seq)
                name = line[1:].split()[0]
                seq = []
            elif name is not None:
                seq.append(line)
    if name is not None:
        yield name, "".join(seq)


def checkv_records(directory, quality, sources, input_sequences=None):
    """Join both CheckV FASTAs to parent evidence; never silently drop a parent.

    CheckV (1.1.1, ``modules/contamination.py``) writes a sequence without host regions unchanged to
    viruses.fna and each viral region of a provirus to proviruses.fna as ``PARENT_N`` (N counts the
    viral regions from 1) with the description ``START-END/LENGTH`` (1-based, inclusive). Every record
    carries ``parent_id``, ``region_start`` and ``region_end`` (1 to the length for a whole sequence)
    and ``region_count``, the number of viral regions of its parent. CheckV's quality row describes the
    parent (completeness over the summed viral length, contamination as the parent's host share), so
    every region, a single one included, needs a quality row of its own (``region_quality``).
    When the parent FASTA is available, verify the bases and the original parent length as well.
    """
    import re

    records = []
    seen_ids = set()
    represented = set()
    totals = {}
    for filename in ("viruses.fna", "proviruses.fna"):
        path = directory / filename
        if not path.is_file():
            raise ValueError(f"missing CheckV sequence output: {path}")
        descriptions = {}
        with path.open(encoding="utf-8") as handle:
            for line in handle:
                if line.startswith(">"):
                    fields = line[1:].strip().split(maxsplit=1)
                    if fields[0] in descriptions:
                        raise ValueError(f"duplicate CheckV sequence ID: {fields[0]}")
                    descriptions[fields[0]] = fields[1] if len(fields) == 2 else ""
        for name, seq in fasta(path):
            parent = name
            coords = ""
            start, end = 1, len(seq)
            if filename == "proviruses.fna":
                match = re.fullmatch(r"(.+)_(\d+)", name)
                if match is None:
                    raise ValueError(f"invalid CheckV provirus ID: {name}")
                parent = match.group(1)
                coords = descriptions[name]
                span = re.fullmatch(r"(\d+)-(\d+)/(\d+)", coords)
                if span is None:
                    raise ValueError(f"invalid CheckV provirus coordinates: {name}")
                start, end, total = map(int, span.groups())
                if not (1 <= start <= end <= total) or len(seq) != end - start + 1:
                    raise ValueError(f"CheckV provirus coordinate/length mismatch: {name}")
                if totals.setdefault(parent, total) != total:
                    raise ValueError(f"CheckV regions of one parent give different lengths: {name}")
            if name in seen_ids or not seq:
                raise ValueError(f"duplicate or empty CheckV sequence: {name}")
            if parent not in quality:
                raise ValueError(f"CheckV sequence missing quality row: {name}/{parent}")
            if parent not in sources or not sources[parent].strip():
                raise ValueError(f"missing caller provenance: {name}/{parent}")
            expected_provirus = filename == "proviruses.fna"
            if (norm(quality[parent].get("provirus", "No")) == "yes") != expected_provirus:
                raise ValueError(f"CheckV provirus status differs from sequence output: {parent}")
            if input_sequences is not None:
                original = input_sequences[parent]
                if expected_provirus and total != len(original):
                    raise ValueError(f"CheckV parent length differs from input sequence {parent}: {name}")
                expected = original[start - 1 : end] if expected_provirus else original
                if seq.upper() != expected.upper():
                    raise ValueError(f"CheckV sequence {name} does not match input sequence {parent}")
            seen_ids.add(name)
            represented.add(parent)
            records.append(
                {
                    "name": name,
                    "parent_id": parent,
                    "sequence": seq,
                    "coordinates": coords,
                    "region_start": start,
                    "region_end": end,
                    "sequence_file": str(path),
                }
            )
    missing = set(quality) - represented
    if missing:
        raise ValueError(f"unrepresented CheckV parents: {sorted(missing)[:10]}")
    counts = {}
    for record in records:
        if record["coordinates"]:
            counts[record["parent_id"]] = counts.get(record["parent_id"], 0) + 1
    for record in records:
        record["region_count"] = counts.get(record["parent_id"], 0)
    return records


def region_quality(path, names):
    """Rows of the second CheckV pass, keyed by region ID; exactly one row per region it was given."""
    with Path(path).open(encoding="utf-8", newline="") as handle:
        raw = list(csv.DictReader(handle, delimiter="\t"))
    rows = {row["contig_id"]: row for row in raw}
    if len(rows) != len(raw) or set(rows) != set(names):
        raise ValueError(f"CheckV region quality rows do not match the regions it was given: {path}")
    return rows


def write_fasta(path, records):
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    with Path(path).open("w", encoding="utf-8") as h:
        for name, seq in records:
            h.write(f">{name}\n{seq}\n")


def classify(seq, q, source_tools, a):
    quality = norm(q.get("checkv_quality", q.get("quality", "Not-determined")))
    contamination = number(q.get("contamination"), 0.0)
    viral_genes = int(number(q.get("viral_genes"), 0))
    host_genes = int(number(q.get("host_genes"), 0))
    callers = {name.strip().casefold() for name in source_tools.split(",") if name.strip()}
    callers.discard("external")  # no caller provenance was supplied for these candidates
    multi_tool = len(callers) > 1
    caller_minimum = getattr(a, "community_min_exact_callers", 2)  # direct invocations before this setting
    if type(caller_minimum) is not int or caller_minimum < 0:
        raise ValueError("community_min_exact_callers requires a nonnegative integer")
    caller_evidence = caller_minimum > 0 and len(callers) >= caller_minimum
    evidence = (
        caller_evidence or viral_genes >= a.min_viral_genes or RANK.get(quality, 0) >= RANK["medium-quality"]
    )
    base = len(seq) >= a.community_min_length and contamination <= a.community_max_contamination
    community = base and evidence
    genome_length_ok = len(seq) >= a.genome_min_length or (
        a.allow_complete_below_length and quality == "complete"
    )
    genome = (
        genome_length_ok
        and contamination <= a.genome_max_contamination
        and RANK.get(quality, 0) >= RANK[a.genome_min_quality]
    )
    reasons = []
    if len(seq) < a.community_min_length:
        reasons.append("below_community_min_length")
    if contamination > a.community_max_contamination:
        reasons.append("community_contamination_above_limit")
    if not evidence:
        reasons.append("insufficient_viral_evidence")
    return (
        community,
        genome,
        quality,
        # CheckV writes NA when it cannot estimate contamination; the audit column keeps that
        # instead of the 0.0 the thresholds above fall back to.
        contamination if is_number(q.get("contamination")) else "NA",
        viral_genes,
        host_genes,
        multi_tool,
        (";".join(reasons) or "community_eligible"),
    )
