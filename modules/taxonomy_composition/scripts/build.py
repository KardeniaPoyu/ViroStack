"""Retained taxonomy composition tables."""

import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "workflow/scripts"))
from summary.source_extensions import write_tsv  # noqa: E402


UNCLASSIFIED = {"", "unclassified", "na", "n/a", "-"}
RANKS = ("family", "genus")


def classify_taxonomy(row, rank):
    """(taxon, classification status) of a vOTU at one rank.

    The status names ``consensus_source``, except where the family came from another tool
    (``consensus_family_source``, decision B4-D10: a PhaBOX family under a geNomad call): the family
    and a genus label made from that family (``FAMILY_Unclassified``) name the family's source.
    """
    value = (row.get(f"consensus_{rank}") or "").strip()
    if value.lower() in UNCLASSIFIED:
        return "Unclassified", "unclassified"
    source = (row.get("consensus_source") or "").strip() or "unspecified_source"
    family_source = (row.get("consensus_family_source") or "").strip()
    family = (row.get("consensus_family") or "").strip()
    if family_source not in {"", "none"} and (rank == "family" or value == f"{family}_Unclassified"):
        source = family_source
    return value, f"classified_by_{source}"


def build_taxonomy(annotation, abundance, outdir):
    aggregate = defaultdict(lambda: {"tpm": 0.0, "votus": set(), "statuses": set()})
    for (sample_id, votu), tpm in abundance.items():
        for rank in RANKS:
            label, status = classify_taxonomy(annotation[votu], rank)
            record = aggregate[(sample_id, rank, label)]
            record["tpm"] += tpm
            if tpm > 0:
                record["votus"].add(votu)
            record["statuses"].add(status)
    rows = []
    for (sample_id, rank, label), record in sorted(aggregate.items()):
        rows.append(
            {
                "sample_id": sample_id,
                "rank": rank,
                "taxon": label,
                "tpm_sum": f"{record['tpm']:.8g}",
                "positive_votu_count": len(record["votus"]),
                "classification_status": ";".join(sorted(record["statuses"])),
                "interpretation": "vOTU DNA abundance aggregated by the stored consensus taxonomy",
            }
        )
    path = outdir / "taxonomy_composition_by_sample.tsv"
    write_tsv(
        path,
        rows,
        [
            "sample_id",
            "rank",
            "taxon",
            "tpm_sum",
            "positive_votu_count",
            "classification_status",
            "interpretation",
        ],
    )
    return path
