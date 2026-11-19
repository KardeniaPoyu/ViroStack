#!/usr/bin/env python3
"""Build a strict DRAM-v context subset and merge it back into catalog annotation.

The VS2 context must be a native ``--prep-for-dramv`` producer output.  Only
catalog representatives whose complete sequence occurs exactly once in that
output are sent to the context-aware DRAM-v pass.  Partial/trimmed/unmatched
VS2 sequences are explicitly audited and never coordinate-lifted.  The normal
catalog annotation remains the complete fallback; exact context rows replace
only matching catalog rows during merge.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import re
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from sequence_io import digest, fasta, read, write

CONTEXT_FIELDS = [
    "context_scaffold",
    "catalog_scaffold",
    "length",
    "sequence_sha256",
    "virsorter_status",
    "mapping_status",
    "reason",
]
NATIVE_CONTEXT = re.compile(r"(?P<source>.+)-cat_[1-6]$")
AFFI_GENE_FIELDS = 12


def sha256_sequence(sequence: str) -> str:
    return hashlib.sha256(sequence.encode("ascii")).hexdigest()


def read_affi(path: Path) -> dict[str, list[tuple[int, int]]]:
    """Parse VS2's native viral-affi-contigs-for-dramv.tab enough for safety."""
    blocks: dict[str, list[tuple[int, int]]] = {}
    source = None
    for line_number, raw in enumerate(path.read_text(encoding="utf-8").splitlines(), 1):
        line = raw.strip()
        if not line:
            continue
        if line.startswith(">"):
            source = line[1:].split("|", 1)[0]
            if not source or source in blocks:
                raise ValueError(f"duplicate/blank affi scaffold at line {line_number}")
            blocks[source] = []
            continue
        if source is None:
            raise ValueError(f"affi record lacks scaffold header at line {line_number}")
        columns = line.split("|")
        if len(columns) != AFFI_GENE_FIELDS:
            raise ValueError("expected 12 pipe-separated native affi gene fields")
        try:
            start, end = int(columns[1]), int(columns[2])
        except ValueError as exc:
            raise ValueError(f"invalid affi coordinates at line {line_number}") from exc
        if start < 1 or end < start:
            raise ValueError(f"invalid affi gene coordinates at line {line_number}")
        blocks[source].append((start, end))
    return blocks


def prepare(catalog: Path, context_fasta: Path, affi: Path, output: Path) -> dict:
    """Write exact VS2 context subset, mapping/audit, and immutable receipts."""
    catalog_records = fasta(catalog)
    context_records = fasta(context_fasta)
    if not catalog_records:
        raise ValueError("empty catalog cannot establish DRAM-v context")
    affi_blocks = read_affi(affi)

    sequence_groups: dict[str, list[str]] = {}
    for catalog_id, sequence in catalog_records.items():
        sequence_groups.setdefault(sequence, []).append(catalog_id)
    duplicate_sequences = {sequence: ids for sequence, ids in sequence_groups.items() if len(ids) > 1}
    # Preserve the frozen catalog. Ambiguous IDs get ordinary annotation only,
    # never an arbitrary first context or unverified coordinate transfer.
    catalog_by_sequence = {sequence: ids[0] for sequence, ids in sequence_groups.items() if len(ids) == 1}

    exact_by_catalog: dict[str, tuple[str, str, str]] = {}
    audited_context: list[dict[str, str | int]] = []
    candidate_reason_by_catalog: dict[str, str] = {
        catalog_id: "ambiguous_identical_catalog_sequence"
        for ids in duplicate_sequences.values()
        for catalog_id in ids
    }
    ambiguous = set()
    for context_id, sequence in context_records.items():
        match = NATIVE_CONTEXT.fullmatch(context_id)
        source_id = match.group("source") if match else ""
        status = "not_mapped"
        reason = "invalid_native_dramv_header"
        catalog_id = ""
        if match:
            coordinates = affi_blocks.get(source_id, [])
            if not coordinates:
                status, reason = "not_mapped", "missing_native_affi_gene_evidence"
            elif any(end > len(sequence) for _, end in coordinates):
                status, reason = "not_mapped", "affi_gene_exceeds_context_sequence"
            else:
                catalog_id = catalog_by_sequence.get(sequence, "")
                if not catalog_id:
                    status, reason = (
                        "not_mapped",
                        (
                            "ambiguous_identical_catalog_sequence"
                            if sequence in duplicate_sequences
                            else "partial_trimmed_or_unmatched_no_coordinate_lift"
                        ),
                    )
                elif re.search(r"__\d+_partial$", source_id):
                    status, reason = "not_mapped", "partial_context_not_eligible"
                    candidate_reason_by_catalog[catalog_id] = reason
                elif catalog_id in exact_by_catalog or catalog_id in ambiguous:
                    ambiguous.add(catalog_id)
                    exact_by_catalog.pop(catalog_id, None)
                    candidate_reason_by_catalog[catalog_id] = "duplicate_exact_context_sequence"
                    for prior in audited_context:
                        if prior["catalog_scaffold"] == catalog_id:
                            prior["mapping_status"] = "not_mapped"
                            prior["reason"] = "duplicate_exact_context_sequence"
                    status, reason = "not_mapped", "duplicate_exact_context_sequence"
                    catalog_id = ""
                else:
                    exact_by_catalog[catalog_id] = (context_id, source_id, sequence)
                    status, reason = "exact_sequence_verified", "native_vs2_context"
        audited_context.append(
            {
                "context_scaffold": context_id,
                "catalog_scaffold": catalog_id,
                "length": len(sequence),
                "sequence_sha256": sha256_sequence(sequence),
                "virsorter_status": source_id,
                "mapping_status": status,
                "reason": reason,
            }
        )

    mapping_rows: list[dict[str, str | int]] = []
    selected: dict[str, str] = {}
    for catalog_id, sequence in catalog_records.items():
        exact = exact_by_catalog.get(catalog_id)
        if exact:
            context_id, source_id, _ = exact
            selected[context_id] = sequence
            mapping_rows.append(
                {
                    "context_scaffold": context_id,
                    "catalog_scaffold": catalog_id,
                    "length": len(sequence),
                    "sequence_sha256": sha256_sequence(sequence),
                    "virsorter_status": source_id,
                    "mapping_status": "exact_sequence_verified",
                    "reason": "native_vs2_context",
                }
            )
        else:
            mapping_rows.append(
                {
                    "context_scaffold": "",
                    "catalog_scaffold": catalog_id,
                    "length": len(sequence),
                    "sequence_sha256": sha256_sequence(sequence),
                    "virsorter_status": "",
                    "mapping_status": "ordinary_annotation_only",
                    "reason": candidate_reason_by_catalog.get(catalog_id, "no_exact_native_vs2_context"),
                }
            )

    output.mkdir(parents=True, exist_ok=True)
    context_subset = output / "exact_context_subset.fa"
    with context_subset.open("w", encoding="utf-8") as handle:
        for context_id, sequence in selected.items():
            handle.write(f">{context_id}\n{sequence}\n")
    write(output / "id_map.tsv", mapping_rows, CONTEXT_FIELDS)
    write(output / "context_audit.tsv", audited_context, CONTEXT_FIELDS)
    receipt = {
        "schema_version": 1,
        "ambiguous_catalog_sequence_groups": len(duplicate_sequences),
        "ambiguous_catalog_scaffolds": sorted(
            candidate_reason_by_catalog[k] and k for ids in duplicate_sequences.values() for k in ids
        ),
        "status": "exact_context_subset_prepared_not_tool_smoke",
        "catalog": {"path": str(catalog), "sha256": digest(catalog), "sequences": len(catalog_records)},
        "native_vs2_context": {
            "path": str(context_fasta),
            "sha256": digest(context_fasta),
            "sequences": len(context_records),
        },
        "native_vs2_affi": {"path": str(affi), "sha256": digest(affi), "scaffolds": len(affi_blocks)},
        "exact_context_sequences": len(selected),
        "ordinary_annotation_only_sequences": len(catalog_records) - len(selected),
        "limitations": "Partial, trimmed, rotated, reverse-complemented, duplicate, and unmatched VS2 sequences are not coordinate-lifted.",
    }
    (output / "receipt.json").write_text(
        json.dumps(receipt, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    return receipt


def _mapping(mapping: Path, catalog: Path) -> tuple[dict[str, dict[str, str]], dict[str, str]]:
    catalog_records = fasta(catalog)
    rows, _ = read(mapping, CONTEXT_FIELDS)
    by_context: dict[str, dict[str, str]] = {}
    by_catalog: dict[str, str] = {}
    for row in rows:
        catalog_id = row["catalog_scaffold"]
        if catalog_id not in catalog_records or catalog_id in by_catalog:
            raise ValueError("mapping must contain one row for every unique catalog scaffold")
        if int(row["length"]) != len(catalog_records[catalog_id]) or row[
            "sequence_sha256"
        ] != sha256_sequence(catalog_records[catalog_id]):
            raise ValueError("catalog changed since context preparation")
        by_catalog[catalog_id] = row["mapping_status"]
        if row["mapping_status"] == "exact_sequence_verified":
            context_id = row["context_scaffold"]
            if not context_id or context_id in by_context:
                raise ValueError("exact context IDs must be unique and non-empty")
            by_context[context_id] = row
    if set(by_catalog) != set(catalog_records):
        raise ValueError("mapping must cover complete catalog")
    return by_context, catalog_records


def normalize(context_annotations: Path, mapping: Path, catalog: Path, output: Path) -> None:
    """Restore catalog scaffold IDs after a context-only ``DRAM-v.py annotate -v``."""
    by_context, catalog_records = _mapping(mapping, catalog)
    rows, fields = read(
        context_annotations, ["scaffold", "start_position", "end_position", "amg_flags", "auxiliary_score"]
    )
    seen: set[tuple[str, int, int]] = set()
    for row in rows:
        source = row["scaffold"]
        if source not in by_context:
            raise ValueError("context DRAM scaffold absent from exact context map")
        catalog_id = by_context[source]["catalog_scaffold"]
        try:
            start, end = int(row["start_position"]), int(row["end_position"])
            score = float(row["auxiliary_score"])
        except ValueError as exc:
            raise ValueError("context-aware DRAM output has invalid coordinates/auxiliary score") from exc
        if start < 1 or end < start or end > len(catalog_records[catalog_id]):
            raise ValueError("invalid normalized context gene coordinates")
        if score not in {1, 2, 3, 4, 5}:
            raise ValueError("context-aware DRAM output missing/invalid auxiliary score")
        key = (catalog_id, start, end)
        if key in seen:
            raise ValueError("duplicate normalized context gene coordinates")
        seen.add(key)
        row["scaffold"] = catalog_id
        row["context_native_scaffold"] = source
        row["context_status"] = "exact_sequence_verified"
    write(output, rows, [*fields, "context_native_scaffold", "context_status"])


def merge(
    ordinary_annotations: Path,
    context_annotations: Path,
    mapping: Path,
    catalog: Path,
    output: Path,
    receipt: Path,
    min_length_bp: int = 0,
) -> dict:
    """Replace whole catalog scaffolds only where strict context annotations exist.

    DRAM-v legally skips a sequence shorter than ``min_length_bp`` (``--min_contig_size``). Such an exact-context
    sequence has context but was not annotated: it is listed in the receipt and is not required to have rows.
    A sequence at least that long must have context rows, or the merge stops.
    """
    by_context, catalog_records = _mapping(mapping, catalog)
    ordinary_rows, ordinary_fields = read(
        ordinary_annotations, ["scaffold", "start_position", "end_position"]
    )
    context_rows, context_fields = read(
        context_annotations,
        ["scaffold", "start_position", "end_position", "auxiliary_score", "context_status"],
    )
    ordinary_by_scaffold: dict[str, list[dict[str, str]]] = {catalog_id: [] for catalog_id in catalog_records}
    for row in ordinary_rows:
        if row["scaffold"] not in ordinary_by_scaffold:
            raise ValueError("ordinary DRAM annotation contains scaffold absent from catalog")
        ordinary_by_scaffold[row["scaffold"]].append(row)
    context_by_scaffold: dict[str, list[dict[str, str]]] = {}
    for row in context_rows:
        catalog_id = row["scaffold"]
        if catalog_id not in catalog_records or row["context_status"] != "exact_sequence_verified":
            raise ValueError("invalid normalized strict context annotation")
        context_by_scaffold.setdefault(catalog_id, []).append(row)
    expected_context_scaffolds = {row["catalog_scaffold"] for row in by_context.values()}
    below_min_length = sorted(
        catalog_id
        for catalog_id in expected_context_scaffolds
        if len(catalog_records[catalog_id]) < min_length_bp
    )
    expected_context_scaffolds -= set(below_min_length)
    if set(context_by_scaffold) != expected_context_scaffolds:
        raise ValueError("strict context annotation must cover every prepared exact-context scaffold")

    fields = list(dict.fromkeys([*ordinary_fields, *context_fields, "annotation_source", "context_status"]))
    merged: list[dict[str, str]] = []
    for catalog_id in catalog_records:
        if catalog_id in context_by_scaffold:
            for row in context_by_scaffold[catalog_id]:
                merged.append(
                    {
                        **row,
                        "annotation_source": "dramv_context_exact",
                        "context_status": "exact_sequence_verified",
                    }
                )
        else:
            for row in ordinary_by_scaffold[catalog_id]:
                merged.append(
                    {
                        **row,
                        "annotation_source": "dramv_ordinary_catalog",
                        "context_status": "ordinary_annotation_only",
                    }
                )
    write(output, merged, fields)
    payload = {
        "schema_version": 1,
        "status": "ordinary_catalog_annotation_merged_with_exact_context_subset_not_tool_smoke",
        "catalog_sha256": digest(catalog),
        "ordinary_annotations_sha256": digest(ordinary_annotations),
        "context_annotations_sha256": digest(context_annotations),
        "mapping_sha256": digest(mapping),
        "catalog_scaffolds": len(catalog_records),
        "context_replaced_scaffolds": len(context_by_scaffold),
        "context_below_min_length_scaffolds": below_min_length,
        "min_length_bp": min_length_bp,
        "ordinary_only_scaffolds": len(catalog_records) - len(context_by_scaffold),
        "limitations": "Only exact native VS2 context members received auxiliary-score-aware DRAM-v replacement; ordinary catalog annotations are retained for all other members.",
    }
    receipt.parent.mkdir(parents=True, exist_ok=True)
    receipt.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return payload


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="action", required=True)
    prepare_parser = commands.add_parser("prepare")
    for name in ("catalog", "context-fasta", "affi", "output"):
        prepare_parser.add_argument(f"--{name}", type=Path, required=True)
    normalize_parser = commands.add_parser("normalize")
    for name in ("annotations", "mapping", "catalog", "output"):
        normalize_parser.add_argument(f"--{name}", type=Path, required=True)
    merge_parser = commands.add_parser("merge")
    for name in ("ordinary-annotations", "context-annotations", "mapping", "catalog", "output", "receipt"):
        merge_parser.add_argument(f"--{name}", type=Path, required=True)
    merge_parser.add_argument("--min-length-bp", type=int, default=0)
    args = parser.parse_args()
    if args.action == "prepare":
        prepare(args.catalog, args.context_fasta, args.affi, args.output)
    elif args.action == "normalize":
        normalize(args.annotations, args.mapping, args.catalog, args.output)
    else:
        merge(
            args.ordinary_annotations,
            args.context_annotations,
            args.mapping,
            args.catalog,
            args.output,
            args.receipt,
            min_length_bp=args.min_length_bp,
        )


if __name__ == "__main__":
    main()
