#!/usr/bin/env python3
"""Build an auditable AMG candidate table from DRAM-v, CheckV and abundance.

This script deliberately separates DRAM-v candidate flags from a final AMG
claim. A high-confidence row requires DRAM-v M with no A/V/P/T flags,
auxiliary_score in 1..3 from exact-sequence VirSorter2 context
(context_status exact_sequence_verified), a CheckV Complete/High-quality scaffold
with low contamination, and a gene that cannot lie in a CheckV host flank: with CheckV
region coordinates (--checkv-regions, CheckV contamination.tsv) the gene overlaps no host
region; where its carrier has no host-region coordinates (no table, or none marked) the
carrier's CheckV contamination is 0 (above 0 the gene may sit in a host flank; NA leaves the
tier to the other rules and is written unknown in checkv_contamination_state). Every other
flagged gene is review, with the reasons. The tier is evidence about the gene and does not
depend on the samples: whether the carrying vOTU has TPM > 0 in at least one sample is the
separate column detected_in_samples, and the samples with TPM > 0 are positive_samples. Every row
names the abundance policy it was read from (abundance_policy); the result_summary AMG tables take
detection from the same matrix and compare it sample by sample through positive_samples.
Opt-in (--demote-scaffolds): a gene on a listed scaffold (a vOTU flagged likely bacterial)
cannot be high_confidence; it is reported as review with reason carrier_votu_likely_bacterial.
A candidate is counted as an AMG gene (counted_as_amg_gene, amg_gene_count) only with M and
none of the non-metabolic flags A/V/P/T; the other candidates stay listed with their flags for review.
Opt-in (--exclude-scaffolds): genes on a listed scaffold (likely-bacterial carriers the study
excludes) are left out of every output; the wrapper reports the excluded carriers.
"""

from __future__ import annotations

import argparse
import csv
import math
from collections import Counter, defaultdict
from pathlib import Path


QUALITY_HIGH = {"Complete", "High-quality"}
CONTEXT_VERIFIED = "exact_sequence_verified"
# CheckV contamination.tsv writes NA region columns for a sequence without a host region.
NO_REGIONS = {"", "NA"}


def read_tsv(path: Path):
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fields = reader.fieldnames or []
        if not fields or len(fields) != len(set(fields)):
            raise ValueError(f"invalid/duplicate header: {path}")
        for row in reader:
            if None in row or any(v is None for v in row.values()):
                raise ValueError(f"ragged row: {path}")
            yield row


def parse_float(value: str | None) -> float | None:
    if value in (None, "", "NA", "N/A", "-"):
        return None
    try:
        parsed = float(value)
        return parsed if math.isfinite(parsed) else None
    except ValueError:
        return None


def is_candidate(flag: str) -> bool:
    """A DRAM-v gene with an auxiliary flag other than F alone is an AMG candidate."""
    return bool(flag) and flag != "F"


def counted_as_amg(flag: str) -> bool:
    """M and none of the non-metabolic flags A (cell entry), V (viral), P (peptidase), T (transposon)."""
    return "M" in flag and not set(flag) & set("AVPT")


# checkv_region values (decision B4-D8, audit V32): the gene overlaps a CheckV host region; it lies on a
# carrier with a host region and overlaps none; CheckV marked no host region on its carrier; no table.
HOST_REGION, VIRAL_REGION, NO_HOST_REGION, NOT_CHECKED = (
    "host_region",
    "viral_region",
    "no_host_region",
    "not_checked",
)
# Abundance policies a TPM matrix can come from (viral_abundance policies, or an explicit matrix).
ABUNDANCE_POLICIES = ("breadth_filtered", "primary", "strict", "explicit")


def read_host_regions(path: Path) -> dict[str, list[tuple[int, int]]]:
    """CheckV contamination.tsv: contig -> its host regions (1-based inclusive bp; [] for none)."""
    regions = {}
    for row in read_tsv(path):
        contig = row.get("contig_id", "")
        if not contig or contig in regions or not {"region_types", "region_coords_bp"} <= set(row):
            raise ValueError("duplicate/blank CheckV contamination contig or missing region columns")
        if row["region_types"] in NO_REGIONS and row["region_coords_bp"] in NO_REGIONS:
            regions[contig] = []
            continue
        types, spans = row["region_types"].split(","), row["region_coords_bp"].split(",")
        if len(types) != len(spans) or not set(types) <= {"host", "viral"}:
            raise ValueError(f"invalid CheckV region types or coordinates for {contig}")
        host = []
        for kind, span in zip(types, spans):
            start, _, end = span.partition("-")
            if not (start.isdigit() and end.isdigit()) or not 1 <= int(start) <= int(end):
                raise ValueError(f"invalid CheckV region coordinates for {contig}: {span}")
            if kind == "host":
                host.append((int(start), int(end)))
        regions[contig] = host
    return regions


def checkv_region(regions, scaffold: str, start: int, end: int) -> str:
    """Where the gene lies against CheckV's host regions (the four values above)."""
    if regions is None:
        return NOT_CHECKED
    if scaffold not in regions:
        raise ValueError(f"AMG scaffold {scaffold} is missing from the CheckV contamination table")
    if not regions[scaffold]:
        return NO_HOST_REGION
    overlaps = any(low <= end and start <= high for low, high in regions[scaffold])
    return HOST_REGION if overlaps else VIRAL_REGION


def contamination_state(value: float | None) -> str:
    """CheckV contamination of the carrier: zero, above_zero, or unknown (NA or not a number)."""
    if value is None:
        return "unknown"
    return "above_zero" if value > 0 else "zero"


def read_abundance(path: Path):
    """vOTU -> TPM summary; a table with a vOTU column and no rows (empty catalog) gives {}."""
    abundance = {}
    with path.open(newline="") as handle:
        fields = set(next(csv.reader(handle, delimiter="\t"), []))
    rows = read_tsv(path)
    id_key = next((key for key in ("votu", "vOTU", "feature", "ContigID") if key in fields), None)
    if id_key is None:
        raise SystemExit(f"abundance table has no recognizable vOTU column: {path}")
    sample_key = "sample_id" if "sample_id" in fields else ("sample" if "sample" in fields else "")
    if sample_key and "tpm" in fields:
        long_values = defaultdict(dict)
        for row in rows:
            votu = row.get(id_key, "")
            sample = row.get(sample_key, "")
            value = parse_float(row.get("tpm"))
            if not votu or not sample or sample in long_values[votu]:
                raise ValueError("duplicate/blank abundance vOTU-sample ID")
            if value is None or value < 0:
                raise ValueError("invalid abundance TPM")
            if votu and sample:
                long_values[votu][sample] = value
        for votu, sample_values in long_values.items():
            abundance[votu] = summarize_tpm(sample_values)
        return abundance
    for row in rows:
        votu = row.get(id_key, "")
        if not votu or votu in abundance:
            raise ValueError("duplicate/blank abundance vOTU")
        sample_values = {
            key: parse_float(value)
            for key, value in row.items()
            if key not in {"votu", "vOTU", "feature", "ContigID", "sample", "sample_id"}
        }
        if any(v is None or v < 0 for v in sample_values.values()):
            raise ValueError("invalid abundance value")
        abundance[votu] = summarize_tpm(sample_values)
    return abundance


def summarize_tpm(sample_values: dict) -> dict:
    """Highest and mean TPM, positive-sample count and the positive samples themselves (audit V44)."""
    values = list(sample_values.values())
    positive = sorted(sample for sample, value in sample_values.items() if value > 0)
    return {
        "max_tpm": max(values, default=0.0),
        "mean_tpm": sum(values) / len(values) if values else 0.0,
        "sample_count": len(positive),
        "positive_samples": ";".join(positive),
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--annotations", required=True, type=Path)
    parser.add_argument("--checkv", required=True, type=Path)
    parser.add_argument("--abundance", required=True, type=Path)
    parser.add_argument(
        "--abundance-policy",
        required=True,
        choices=ABUNDANCE_POLICIES,
        help="policy of the --abundance matrix, written to every row (abundance_policy)",
    )
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--votu-summary", required=True, type=Path)
    parser.add_argument("--qc-summary", required=True, type=Path)
    parser.add_argument("--max-contamination", type=float, default=5.0)
    parser.add_argument(
        "--demote-scaffolds",
        type=Path,
        help="optional file of scaffold IDs (one per line) whose genes cannot be high_confidence",
    )
    parser.add_argument(
        "--exclude-scaffolds",
        type=Path,
        help="optional file of scaffold IDs (one per line) whose genes are left out of the outputs",
    )
    parser.add_argument(
        "--checkv-regions",
        type=Path,
        help="optional CheckV contamination.tsv; a gene overlapping a host region cannot be high_confidence",
    )
    args = parser.parse_args()
    demoted = set()
    if args.demote_scaffolds:
        demoted = {line.strip() for line in args.demote_scaffolds.read_text().splitlines() if line.strip()}
    excluded = set()
    if args.exclude_scaffolds:
        excluded = {line.strip() for line in args.exclude_scaffolds.read_text().splitlines() if line.strip()}

    for path in (args.annotations, args.checkv, args.abundance):
        if not path.is_file() or path.stat().st_size == 0:
            raise SystemExit(f"missing or empty input: {path}")

    checkv = {}
    for row in read_tsv(args.checkv):
        contig = row.get("contig_id") or row.get("name") or row.get("contig")
        if not contig or contig in checkv or "checkv_quality" not in row:
            raise ValueError("duplicate/blank CheckV contig or missing quality header")
        checkv[contig] = row

    regions = read_host_regions(args.checkv_regions) if args.checkv_regions else None

    # An empty abundance table is accepted only together with an empty annotation table:
    # every annotated scaffold must have an abundance row (checked per gene below).
    abundance = read_abundance(args.abundance)
    by_votu = defaultdict(list)
    candidate_rows = []
    candidate_scaffolds = set()
    gene_keys = set()

    for row in read_tsv(args.annotations):
        scaffold = row.get("scaffold", "")
        if not {"scaffold", "start_position", "end_position", "amg_flags"} <= set(row):
            raise ValueError("missing DRAM annotation schema")
        start, end = parse_float(row["start_position"]), parse_float(row["end_position"])
        if start is None or end is None or start < 1 or end < start or int(start) != start or int(end) != end:
            raise ValueError("invalid DRAM gene coordinates")
        key = (scaffold, int(start), int(end))
        if key in gene_keys:
            raise ValueError("duplicate DRAM gene coordinates")
        gene_keys.add(key)
        if scaffold not in checkv or scaffold not in abundance:
            raise ValueError("DRAM scaffold missing from CheckV/abundance")
        flag = row.get("amg_flags", "")
        if not scaffold or not is_candidate(flag) or scaffold in excluded:
            continue
        candidate_scaffolds.add(scaffold)
        quality = checkv.get(scaffold, {})
        quality_label = quality.get("checkv_quality", "Not-determined")
        contamination = parse_float(quality.get("contamination"))
        abundance_row = abundance.get(scaffold, summarize_tpm({}))
        reasons = []
        if (
            quality_label in QUALITY_HIGH
            and contamination is not None
            and contamination <= args.max_contamination
        ):
            quality_ok = True
        else:
            quality_ok = False
            reasons.append("checkv_not_high_quality")
        if scaffold not in abundance:
            reasons.append("abundance_missing")
        if not quality:
            reasons.append("checkv_missing")
        aux = parse_float(row.get("auxiliary_score"))
        context_status = row.get("context_status", "not_supplied")
        context_verified = context_status == CONTEXT_VERIFIED
        context_ok = counted_as_amg(flag) and aux in (1, 2, 3) and context_verified
        region = checkv_region(regions, scaffold, int(start), int(end))
        contamination_known = contamination_state(contamination)
        # Without host-region coordinates for the carrier, contamination above 0 means the gene may
        # sit in a host flank (B4-D8); unknown contamination leaves the tier to the other rules.
        flank_possible = region in (NOT_CHECKED, NO_HOST_REGION) and contamination_known == "above_zero"
        if "M" not in flag:
            reasons.append("no_metabolic_flag")
        if set(flag) & set("AVPT"):
            reasons.append("excluded_viral_structure_or_transposon_flag")
        if aux is None:
            reasons.append("auxiliary_context_missing")
        elif aux not in (1, 2, 3):
            reasons.append("auxiliary_score_not_high_confidence")
        if aux is not None and not context_verified:
            # An auxiliary score that is not from exact-sequence VS2 context does not describe this gene.
            reasons.append("context_not_exact_sequence_verified")
        if region == HOST_REGION:
            reasons.append("gene_in_checkv_host_region")
        if flank_possible:
            reasons.append("checkv_contamination_without_host_coordinates")
        if scaffold in demoted:
            reasons.append("carrier_votu_likely_bacterial")
        # Gene evidence only; detection in the samples of this run is detected_in_samples.
        tier = (
            "high_confidence"
            if context_ok
            and quality_ok
            and region != HOST_REGION
            and not flank_possible
            and scaffold not in demoted
            else "review"
        )
        candidate = {
            "scaffold": scaffold,
            "gene_position": row.get("gene_position", ""),
            "start_position": row.get("start_position", ""),
            "end_position": row.get("end_position", ""),
            "strandedness": row.get("strandedness", ""),
            "rank": row.get("rank", ""),
            "amg_flags": flag,
            "auxiliary_score": row.get("auxiliary_score", ""),
            "context_status": context_status,
            "ko_id": row.get("ko_id", ""),
            "kegg_hit": row.get("kegg_hit", ""),
            "pfam_hits": row.get("pfam_hits", ""),
            "cazy_ids": row.get("cazy_ids", ""),
            "cazy_best_hit": row.get("cazy_best_hit", ""),
            "checkv_quality": quality_label,
            "checkv_completeness": quality.get("completeness", ""),
            "checkv_contamination": quality.get("contamination", ""),
            "checkv_provirus": quality.get("provirus", ""),
            "max_tpm": f"{abundance_row['max_tpm']:.6g}",
            "mean_tpm": f"{abundance_row['mean_tpm']:.6g}",
            "sample_count": abundance_row["sample_count"],
            "evidence_tier": tier,
            "review_reason": ";".join(dict.fromkeys(reasons)),
            "checkv_region": region,
            "detected_in_samples": str(abundance_row["max_tpm"] > 0).lower(),
            "counted_as_amg_gene": str(counted_as_amg(flag)).lower(),
            "checkv_contamination_state": contamination_known,
            "abundance_policy": args.abundance_policy,
            "positive_samples": abundance_row["positive_samples"],
        }
        candidate_rows.append(candidate)
        by_votu[scaffold].append(candidate)

    checkv_overlap = candidate_scaffolds.intersection(checkv)
    if candidate_scaffolds and not checkv_overlap:
        raise SystemExit(
            "CheckV IDs do not overlap DRAM-v scaffold IDs; refusing to produce unsupported AMG tiers"
        )
    missing_checkv = candidate_scaffolds.difference(checkv)
    if missing_checkv:
        raise SystemExit(
            f"CheckV is missing {len(missing_checkv)} AMG scaffold IDs; refusing to produce partial tiers"
        )
    abundance_overlap = candidate_scaffolds.intersection(abundance)
    if candidate_scaffolds and not abundance_overlap:
        raise SystemExit(
            "abundance IDs do not overlap DRAM-v scaffold IDs; refusing to produce unsupported AMG tiers"
        )
    missing_abundance = candidate_scaffolds.difference(abundance)
    if missing_abundance:
        raise SystemExit(
            f"abundance is missing {len(missing_abundance)} AMG scaffold IDs; refusing to produce partial tiers"
        )

    fields = (
        list(candidate_rows[0])
        if candidate_rows
        else [
            "scaffold",
            "gene_position",
            "start_position",
            "end_position",
            "strandedness",
            "rank",
            "amg_flags",
            "auxiliary_score",
            "context_status",
            "ko_id",
            "kegg_hit",
            "pfam_hits",
            "cazy_ids",
            "cazy_best_hit",
            "checkv_quality",
            "checkv_completeness",
            "checkv_contamination",
            "checkv_provirus",
            "max_tpm",
            "mean_tpm",
            "sample_count",
            "evidence_tier",
            "review_reason",
            "checkv_region",
            "detected_in_samples",
            "counted_as_amg_gene",
            "checkv_contamination_state",
            "abundance_policy",
            "positive_samples",
        ]
    )
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields)
        writer.writeheader()
        writer.writerows(candidate_rows)

    votu_rows = []
    for scaffold, rows in sorted(by_votu.items()):
        tiers = Counter(row["evidence_tier"] for row in rows)
        flags = sorted({row["amg_flags"] for row in rows})
        first = rows[0]
        counted = sum(row["counted_as_amg_gene"] == "true" for row in rows)
        votu_rows.append(
            {
                "scaffold": scaffold,
                "amg_gene_count": counted,
                "amg_flags": ";".join(flags),
                "high_confidence_gene_count": tiers["high_confidence"],
                "review_gene_count": tiers["review"],
                "not_supported_gene_count": tiers["not_supported"],
                "checkv_quality": first["checkv_quality"],
                "checkv_completeness": first["checkv_completeness"],
                "checkv_contamination": first["checkv_contamination"],
                "max_tpm": first["max_tpm"],
                "mean_tpm": first["mean_tpm"],
                "sample_count": first["sample_count"],
                "votu_evidence_tier": (
                    "high_confidence"
                    if tiers["high_confidence"]
                    else "review"
                    if tiers["review"]
                    else "not_supported"
                ),
                "detected_in_samples": first["detected_in_samples"],
                "candidate_gene_count": len(rows),
                "non_metabolic_flag_gene_count": len(rows) - counted,
                "abundance_policy": args.abundance_policy,
            }
        )
    args.votu_summary.parent.mkdir(parents=True, exist_ok=True)
    with args.votu_summary.open("w", newline="") as handle:
        fields = (
            list(votu_rows[0])
            if votu_rows
            else [
                "scaffold",
                "amg_gene_count",
                "amg_flags",
                "high_confidence_gene_count",
                "review_gene_count",
                "not_supported_gene_count",
                "checkv_quality",
                "checkv_completeness",
                "checkv_contamination",
                "max_tpm",
                "mean_tpm",
                "sample_count",
                "votu_evidence_tier",
                "detected_in_samples",
                "candidate_gene_count",
                "non_metabolic_flag_gene_count",
                "abundance_policy",
            ]
        )
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields)
        writer.writeheader()
        writer.writerows(votu_rows)

    qc = Counter(row["evidence_tier"] for row in candidate_rows)
    qc.update(Counter(f"votu_{row['votu_evidence_tier']}" for row in votu_rows))
    args.qc_summary.parent.mkdir(parents=True, exist_ok=True)
    with args.qc_summary.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["metric", "count"])
        writer.writerows(sorted(qc.items()))

    print(f"amg_genes={len(candidate_rows)} amg_votus={len(votu_rows)} tiers={dict(qc)}")


if __name__ == "__main__":
    main()
