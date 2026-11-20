"""Display the same saved neighboring gene annotations as the legacy table."""

from collections import Counter, defaultdict

from summary.source_extensions import parse_number, write_tsv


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
