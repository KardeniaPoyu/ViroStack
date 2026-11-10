"""Report-only genome-context columns for AMG candidate genes; evidence tiers are not changed.

For each row of the AMG genes table:
  distance_to_contig_end_bp  bases between the gene and the nearer contig end (catalog length)
  at_contig_end              distance <= the configured window
  nearby_mobile_genes        neighbours within N genes (same scaffold, coordinate order) whose
                             DRAM-v kegg_hit/pfam_hits match the mobile-gene expression or whose
                             is_transposon is true
  votu_likely_bacterial,
  votu_plasmid_like          the carrying vOTU's contamination_flags values (not_run without them)
The opt-in tier demotion for likely-bacterial carriers lives in build_joint_amg_evidence.py.
"""

from __future__ import annotations

import re
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from lib.fasta import sequence_lengths  # noqa: E402
from lib.states import NOT_APPLICABLE  # noqa: E402
from lib.tables import read_tsv, write_tsv  # noqa: E402

CONTEXT_FIELDS = [
    "contig_length",
    "distance_to_contig_end_bp",
    "at_contig_end",
    "nearby_mobile_genes",
    "near_mobile_gene",
    "votu_likely_bacterial",
    "votu_plasmid_like",
]
MOBILE_TEXT = ("kegg_hit", "pfam_hits")
NOT_RUN = "not_run"


def coordinates(row: dict[str, str], where: str) -> tuple[int, int]:
    try:
        start, end = int(row["start_position"]), int(row["end_position"])
    except ValueError:
        raise ValueError(f"{where}: non-integer gene coordinates") from None
    if start < 1 or end < start:
        raise ValueError(f"{where}: invalid gene coordinates {start}-{end}")
    return start, end


def is_mobile(row: dict[str, str], pattern: re.Pattern) -> bool:
    text = " ".join(row.get(column, "") for column in MOBILE_TEXT)
    return bool(pattern.search(text)) or row.get("is_transposon", "").strip().lower() == "true"


def gene_order(path: Path, pattern: re.Pattern) -> dict[str, list[tuple[int, int, bool]]]:
    """All DRAM-v genes per scaffold in coordinate order, with their mobile-gene match."""
    _, rows = read_tsv(path, required=("scaffold", "start_position", "end_position"))
    genes = defaultdict(list)
    for row in rows:
        start, end = coordinates(row, f"{path}/{row['scaffold']}")
        genes[row["scaffold"]].append((start, end, is_mobile(row, pattern)))
    return {scaffold: sorted(items) for scaffold, items in genes.items()}


def read_flags(path: Path) -> dict[str, dict[str, str]]:
    _, rows = read_tsv(path, required=("votu", "likely_bacterial", "plasmid_like"))
    flags = {}
    for row in rows:
        if row["votu"] in flags:
            raise ValueError(f"{path}: duplicate vOTU {row['votu']}")
        flags[row["votu"]] = row
    return flags


def likely_bacterial(path: Path) -> set[str]:
    """vOTUs whose likely_bacterial flag is true; unresolved and false are not included."""
    return {votu for votu, row in read_flags(path).items() if row["likely_bacterial"] == "true"}


def end_columns(scaffold: str, start: int, end: int, lengths: dict | None, window: int) -> dict:
    if lengths is None:
        return {"contig_length": None, "distance_to_contig_end_bp": None, "at_contig_end": NOT_APPLICABLE}
    if scaffold not in lengths:
        raise ValueError(f"AMG scaffold {scaffold} is not a catalog representative")
    length = lengths[scaffold]
    if end > length:
        raise ValueError(f"AMG gene {scaffold}:{start}-{end} extends past the contig length {length}")
    distance = min(start - 1, length - end)
    return {
        "contig_length": length,
        "distance_to_contig_end_bp": distance,
        "at_contig_end": str(distance <= window).lower(),
    }


def mobile_columns(scaffold: str, start: int, end: int, genes: dict, window: int) -> dict:
    order = genes.get(scaffold, [])
    index = next((i for i, gene in enumerate(order) if gene[:2] == (start, end)), None)
    if index is None:
        raise ValueError(f"AMG gene {scaffold}:{start}-{end} is absent from the DRAM-v annotations")
    neighbours = order[max(0, index - window) : index] + order[index + 1 : index + 1 + window]
    hits = [f"{gene[0]}-{gene[1]}" for gene in neighbours if gene[2]]
    return {
        "nearby_mobile_genes": ";".join(hits) if hits else "none",
        "near_mobile_gene": str(bool(hits)).lower(),
    }


def flag_columns(scaffold: str, flags: dict | None) -> dict:
    if flags is None:
        return {"votu_likely_bacterial": NOT_RUN, "votu_plasmid_like": NOT_RUN}
    if scaffold not in flags:
        raise ValueError(f"AMG scaffold {scaffold} is absent from the contamination flags")
    row = flags[scaffold]
    return {"votu_likely_bacterial": row["likely_bacterial"], "votu_plasmid_like": row["plasmid_like"]}


def add_context(
    genes_path: Path,
    annotations: Path,
    catalog: Path | None,
    flags_path: Path | None,
    end_window: int,
    mobile_window: int,
    mobile_pattern: str,
) -> None:
    """Rewrite the AMG genes table with CONTEXT_FIELDS appended; existing columns are untouched."""
    if end_window < 0 or mobile_window < 1:
        raise ValueError("contig_end_window_bp must be >= 0 and mobile_gene_window >= 1")
    header, rows = read_tsv(genes_path, required=("scaffold", "start_position", "end_position"))
    if set(CONTEXT_FIELDS) & set(header):
        raise ValueError(f"{genes_path}: context columns are already present")
    genes = gene_order(annotations, re.compile(mobile_pattern, re.IGNORECASE))
    lengths = sequence_lengths(catalog) if catalog else None
    flags = read_flags(flags_path) if flags_path else None
    output = []
    for row in rows:
        scaffold = row["scaffold"]
        start, end = coordinates(row, f"{genes_path}/{scaffold}")
        record = dict(row)
        record.update(end_columns(scaffold, start, end, lengths, end_window))
        record.update(mobile_columns(scaffold, start, end, genes, mobile_window))
        record.update(flag_columns(scaffold, flags))
        output.append(record)
    write_tsv(genes_path, output, header + CONTEXT_FIELDS)
