"""Source-derived independent virome table functions."""

import csv, math
from collections import Counter, defaultdict
from pathlib import Path

UNCLASSIFIED = {"", "unclassified", "na", "n/a", "-"}
RANKS = ("family", "genus")


def read_tsv(path: Path):
    if not path.is_file():
        raise ValueError(f"missing input: {path}")
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def parse_number(value, label: str, *, allow_blank=True):
    if value is None or str(value).strip() in {"", "NA", "N/A", "-"}:
        if allow_blank:
            return None
        raise ValueError(f"missing numeric value in {label}")
    try:
        parsed = float(str(value).strip())
    except ValueError as exc:
        raise ValueError(f"invalid numeric value {value!r} in {label}") from exc
    if not math.isfinite(parsed) or parsed < 0:
        raise ValueError(f"invalid non-negative finite value {value!r} in {label}")
    return parsed


def write_tsv(path: Path, rows, fields):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def annotation_index(rows):
    result = {}
    for row in rows:
        votu = (row.get("votu") or "").strip()
        if not votu:
            raise ValueError("annotation row lacks votu")
        if votu in result:
            raise ValueError(f"duplicate annotation votu: {votu}")
        result[votu] = row
    return result


def abundance_index(rows, known_votus):
    result = {}
    for row in rows:
        sample_id = (row.get("sample_id") or row.get("sample") or "").strip()
        votu = (row.get("votu") or "").strip()
        if not sample_id or not votu:
            raise ValueError("abundance row requires sample_id and votu")
        if votu not in known_votus:
            raise ValueError(f"abundance has vOTU absent from annotation: {votu}")
        key = (sample_id, votu)
        if key in result:
            raise ValueError(f"duplicate abundance row: {sample_id}/{votu}")
        result[key] = parse_number(row.get("tpm"), f"TPM {sample_id}/{votu}", allow_blank=False)
    return result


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


def dram_index(rows):
    result = defaultdict(list)
    for row in rows:
        scaffold = (row.get("scaffold") or "").strip()
        position = (row.get("gene_position") or "").strip()
        if not scaffold or not position:
            continue
        numeric = parse_number(position, f"gene_position {scaffold}", allow_blank=False)
        if int(numeric) != numeric:
            raise ValueError(f"non-integral gene_position {position!r} in {scaffold}")
        copied = dict(row)
        copied["_position"] = int(numeric)
        result[scaffold].append(copied)
    for records in result.values():
        records.sort(key=lambda row: row["_position"])
    return result


def compact_gene(row):
    return "|".join(
        [
            str(row.get("gene_position", "")),
            str(row.get("rank", "")),
            str(row.get("ko_id", "")),
            str(row.get("pfam_hits", "")),
            str(row.get("amg_flags", "")),
            str(row.get("is_transposon", "")),
        ]
    )


def build_amg_context(amg_rows, dram_rows, abundance, outdir, window):
    dram = dram_index(dram_rows)
    indexed = {(scaffold, row["_position"]): row for scaffold, rows in dram.items() for row in rows}
    contexts = []
    carrier = defaultdict(lambda: Counter())
    counted = Counter()
    for amg in amg_rows:
        scaffold = (amg.get("scaffold") or "").strip()
        position = parse_number(amg.get("gene_position"), f"AMG gene_position {scaffold}", allow_blank=False)
        if int(position) != position:
            raise ValueError(f"non-integral AMG gene_position {amg.get('gene_position')!r} in {scaffold}")
        key = (scaffold, int(position))
        if key not in indexed:
            raise ValueError(
                f"AMG evidence gene does not match DRAM-v annotation: {scaffold}/{int(position)}"
            )
        genes = dram[scaffold]
        current_index = next(index for index, row in enumerate(genes) if row["_position"] == int(position))
        left = genes[max(0, current_index - window) : current_index]
        right = genes[current_index + 1 : current_index + 1 + window]
        context = {
            "scaffold": scaffold,
            "gene_position": str(int(position)),
            "start_position": amg.get("start_position", ""),
            "end_position": amg.get("end_position", ""),
            "amg_flags": amg.get("amg_flags", ""),
            "evidence_tier": amg.get("evidence_tier", ""),
            "review_reason": amg.get("review_reason", ""),
            "left_neighbors": ";".join(compact_gene(row) for row in left),
            "right_neighbors": ";".join(compact_gene(row) for row in right),
            "left_neighbor_count": len(left),
            "right_neighbor_count": len(right),
            "context_basis": "adjacent DRAM-v predicted genes on the same vOTU scaffold; annotation context is not expression or experimental validation",
        }
        contexts.append(context)
        carrier[scaffold][amg.get("evidence_tier", "unspecified") or "unspecified"] += 1
        # AMG genes: M and none of the non-metabolic flags A/V/P/T (as in the AMG evidence helper).
        flags = amg.get("amg_flags") or ""
        counted[scaffold] += "M" in flags and not set(flags) & set("AVPT")
    write_tsv(
        outdir / "amg_context.tsv",
        contexts,
        [
            "scaffold",
            "gene_position",
            "start_position",
            "end_position",
            "amg_flags",
            "evidence_tier",
            "review_reason",
            "left_neighbors",
            "right_neighbors",
            "left_neighbor_count",
            "right_neighbor_count",
            "context_basis",
        ],
    )

    carriers = []
    for (sample_id, votu), tpm in sorted(abundance.items()):
        tiers = carrier.get(votu, Counter())
        if not tiers:
            continue
        carriers.append(
            {
                "sample_id": sample_id,
                "votu": votu,
                "tpm": f"{tpm:.8g}",
                "amg_gene_count": counted[votu],
                "high_confidence_gene_count": tiers["high_confidence"],
                "review_gene_count": tiers["review"],
                "not_supported_gene_count": tiers["not_supported"],
                "interpretation": "carrier-vOTU DNA abundance, not individual gene abundance, expression, transfer, or activity",
                "candidate_gene_count": sum(tiers.values()),
            }
        )
    write_tsv(
        outdir / "amg_carrier_abundance.tsv",
        carriers,
        [
            "sample_id",
            "votu",
            "tpm",
            "amg_gene_count",
            "high_confidence_gene_count",
            "review_gene_count",
            "not_supported_gene_count",
            "interpretation",
            "candidate_gene_count",
        ],
    )
