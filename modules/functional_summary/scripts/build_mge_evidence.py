#!/usr/bin/env python3
"""Build a conservative MGE-candidate evidence table from DRAM-v output.

The output is a sequence-similarity/annotation screen. It does not infer
horizontal transfer, mobility in the sample, or expression.
"""

from __future__ import annotations

import argparse
import csv
import math
import sys
from collections import defaultdict
from pathlib import Path

# A DRAM-v gene can name several KOs in one cell (K00001,K07483); each is read (audit V45).
sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "workflow/scripts"))
from lib.cells import ko_ids  # noqa: E402

TRANSPOSE_KOS = {f"K074{n}" for n in range(83, 99)} | {"K14059"}
TRANSPOSE_TEXT = ("transpos", "integrase", "recombinase", "insertion sequence")


def rows(path: Path):
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write(path: Path, fields, records):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        out = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        out.writeheader()
        out.writerows(records)


def classify(row):
    text = " ".join((row.get(k) or "") for k in ("kegg_hit", "pfam_hits", "cazy_hits")).lower()
    transposon = (row.get("is_transposon") or "").lower() == "true"
    reasons = []
    if transposon:
        reasons.append("dram_is_transposon")
    if TRANSPOSE_KOS.intersection(ko_ids(row.get("ko_id"))):
        reasons.append("mge_associated_ko")
    if any(token in text for token in TRANSPOSE_TEXT):
        reasons.append("mge_associated_annotation_text")
    return reasons


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--annotation", required=True, type=Path)
    parser.add_argument("--abundance", required=True, type=Path)
    parser.add_argument("--outdir", required=True, type=Path)
    args = parser.parse_args()

    annotation = rows(args.annotation)
    evidence = []
    by_votu = defaultdict(list)
    for row in annotation:
        votu = (row.get("scaffold") or "").strip()
        reasons = classify(row)
        if not votu or not reasons:
            continue
        record = {
            "votu": votu,
            "gene_position": row.get("gene_position", ""),
            "start_position": row.get("start_position", ""),
            "end_position": row.get("end_position", ""),
            "ko_id": row.get("ko_id", ""),
            "kegg_hit": row.get("kegg_hit", ""),
            "pfam_hits": row.get("pfam_hits", ""),
            "is_transposon": row.get("is_transposon", ""),
            "evidence_basis": ";".join(reasons),
            "interpretation": "MGE-associated annotation candidate; not evidence of transfer, mobility in situ, expression, or causality",
        }
        evidence.append(record)
        by_votu[votu].append(record)

    gene_fields = (
        list(evidence[0])
        if evidence
        else [
            "votu",
            "gene_position",
            "start_position",
            "end_position",
            "ko_id",
            "kegg_hit",
            "pfam_hits",
            "is_transposon",
            "evidence_basis",
            "interpretation",
        ]
    )
    write(args.outdir / "mge_gene_evidence.tsv", gene_fields, evidence)

    votu_records = []
    for votu in sorted(by_votu):
        genes = by_votu[votu]
        votu_records.append(
            {
                "votu": votu,
                "mge_candidate_gene_count": len(genes),
                "dram_transposon_gene_count": sum(r["is_transposon"].lower() == "true" for r in genes),
                "mge_associated_ko_count": sum("mge_associated_ko" in r["evidence_basis"] for r in genes),
                "gene_positions": ";".join(r["gene_position"] for r in genes),
                "interpretation": "vOTU-level candidate screen from DRAM-v annotations; not a mobility or transfer call",
            }
        )
    write(
        args.outdir / "mge_votu_summary.tsv",
        [
            "votu",
            "mge_candidate_gene_count",
            "dram_transposon_gene_count",
            "mge_associated_ko_count",
            "gene_positions",
            "interpretation",
        ],
        votu_records,
    )

    abundance_rows = rows(args.abundance)
    carrier = []
    if abundance_rows and "tpm" in abundance_rows[0] and ({"sample_id", "sample"} & set(abundance_rows[0])):
        sample_key = "sample_id" if "sample_id" in abundance_rows[0] else "sample"
        seen = set()
        for row in abundance_rows:
            votu = (row.get("vOTU") or row.get("votu") or "").strip()
            sample = (row.get(sample_key) or "").strip()
            if not votu or not sample or (sample, votu) in seen:
                raise ValueError("blank or duplicate long-format abundance key")
            seen.add((sample, votu))
            if votu not in by_votu:
                continue
            try:
                tpm = float(row["tpm"])
            except (TypeError, ValueError) as exc:
                raise ValueError(f"invalid TPM for {sample}/{votu}") from exc
            if not math.isfinite(tpm) or tpm < 0:
                raise ValueError(f"invalid TPM for {sample}/{votu}")
            carrier.append(
                {
                    "sample_id": sample,
                    "votu": votu,
                    "tpm": f"{tpm:.8g}",
                    "mge_candidate_gene_count": len(by_votu[votu]),
                    "interpretation": "carrier-vOTU DNA abundance; not individual gene abundance, transfer, or expression",
                }
            )
    else:
        for row in abundance_rows:
            votu = (row.get("vOTU") or row.get("votu") or "").strip()
            if votu not in by_votu:
                continue
            for sample, value in row.items():
                if sample in {"vOTU", "votu"} or not str(value).strip():
                    continue
                try:
                    tpm = float(value)
                except ValueError as exc:
                    raise ValueError(f"invalid TPM for {sample}/{votu}") from exc
                if not math.isfinite(tpm) or tpm < 0:
                    raise ValueError(f"invalid TPM for {sample}/{votu}")
                carrier.append(
                    {
                        "sample_id": sample,
                        "votu": votu,
                        "tpm": f"{tpm:.8g}",
                        "mge_candidate_gene_count": len(by_votu[votu]),
                        "interpretation": "carrier-vOTU DNA abundance; not individual gene abundance, transfer, or expression",
                    }
                )
    write(
        args.outdir / "mge_carrier_abundance.tsv",
        [
            "sample_id",
            "votu",
            "tpm",
            "mge_candidate_gene_count",
            "interpretation",
        ],
        carrier,
    )

    write(
        args.outdir / "mge_evidence_manifest.tsv",
        ["field", "value"],
        [
            {"field": "annotation", "value": str(args.annotation)},
            {"field": "abundance", "value": str(args.abundance)},
            {"field": "candidate_votu_count", "value": str(len(votu_records))},
            {"field": "candidate_gene_count", "value": str(len(evidence))},
            {"field": "interpretation", "value": "candidate annotation screen, not transfer/mobility proof"},
        ],
    )


if __name__ == "__main__":
    main()
