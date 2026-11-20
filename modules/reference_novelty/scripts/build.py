"""Retained reference comparison tables."""

import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "workflow/scripts"))
from summary.source_extensions import parse_number, write_tsv  # noqa: E402


def novelty_label(row, identity_threshold, coverage_threshold):
    pident = parse_number(row.get("imgvr_pident"), "imgvr_pident")
    qcov = parse_number(row.get("imgvr_qcov"), "imgvr_qcov")
    if pident is None or qcov is None:
        return "no_imgvr_hit_at_search_threshold"
    if pident >= identity_threshold and qcov >= coverage_threshold:
        return "imgvr_match_at_audited_threshold"
    return "imgvr_related_below_audited_threshold"


def build_novelty(annotation, abundance, outdir, identity_threshold, coverage_threshold):
    per_votu = []
    by_votu = {}
    for votu, row in sorted(annotation.items()):
        status = novelty_label(row, identity_threshold, coverage_threshold)
        record = {
            "votu": votu,
            "imgvr_status": status,
            "imgvr_uvig": row.get("imgvr_uvig", ""),
            "imgvr_pident": row.get("imgvr_pident", ""),
            "imgvr_qcov": row.get("imgvr_qcov", ""),
            "imgvr_scov": row.get("imgvr_scov", ""),
            "imgvr_evalue": row.get("imgvr_evalue", ""),
            "imgvr_bitscore": row.get("imgvr_bitscore", ""),
            "catalog": "IMG/VR",
            "identity_threshold_percent": f"{identity_threshold:g}",
            "query_coverage_threshold_percent": f"{coverage_threshold * 100:g}",
            "interpretation": "database comparison status only; no public IMG/VR hit is not evidence of a novel virus",
        }
        per_votu.append(record)
        by_votu[votu] = record
    write_tsv(
        outdir / "novelty_by_votu.tsv",
        per_votu,
        list(per_votu[0])
        if per_votu
        else [
            "votu",
            "imgvr_status",
            "imgvr_uvig",
            "imgvr_pident",
            "imgvr_qcov",
            "imgvr_scov",
            "imgvr_evalue",
            "imgvr_bitscore",
            "catalog",
            "identity_threshold_percent",
            "query_coverage_threshold_percent",
            "interpretation",
        ],
    )

    per_sample = []
    for (sample_id, votu), tpm in sorted(abundance.items()):
        record = by_votu[votu]
        per_sample.append(
            {
                "sample_id": sample_id,
                "votu": votu,
                "imgvr_status": record["imgvr_status"],
                "tpm": f"{tpm:.8g}",
                "interpretation": "vOTU DNA abundance grouped by IMG/VR comparison status",
            }
        )
    write_tsv(
        outdir / "novelty_by_sample.tsv",
        per_sample,
        ["sample_id", "votu", "imgvr_status", "tpm", "interpretation"],
    )

    counts = Counter(row["imgvr_status"] for row in per_votu)
    write_tsv(
        outdir / "novelty_threshold_manifest.tsv",
        [
            {
                "catalog": "IMG/VR",
                "identity_threshold_percent": f"{identity_threshold:g}",
                "query_coverage_threshold_percent": f"{coverage_threshold * 100:g}",
                "search_status": "uses best hit retained by the upstream IMG/VR search and master-table builder",
                "classification_boundary": "does not assign species, genus, family, or novelty from this single comparison",
                "votu_count": len(per_votu),
                "matched_count": counts["imgvr_match_at_audited_threshold"],
                "related_below_threshold_count": counts["imgvr_related_below_audited_threshold"],
                "no_hit_count": counts["no_imgvr_hit_at_search_threshold"],
            }
        ],
        [
            "catalog",
            "identity_threshold_percent",
            "query_coverage_threshold_percent",
            "search_status",
            "classification_boundary",
            "votu_count",
            "matched_count",
            "related_below_threshold_count",
            "no_hit_count",
        ],
    )
