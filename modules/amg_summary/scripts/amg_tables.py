"""The established descriptive summaries of saved AMG observations."""

from collections import Counter, defaultdict

from lib.cells import ko_ids
from summary.source_branches import fmt, parse_float, read_abundance_index, write_tsv


AMG_TIER_ORDER = ["high_confidence", "review", "not_supported"]


def counted_as_amg(flags):
    """M and none of the non-metabolic flags A/V/P/T (as build_joint_amg_evidence.counted_as_amg)."""
    flags = flags or ""
    return "M" in flags and not set(flags) & set("AVPT")


def gene_counted_as_amg(row):
    """The gene table's ``counted_as_amg_gene`` (true/false); the same flag rule for a table without it."""
    if "counted_as_amg_gene" not in row:
        return counted_as_amg(row.get("amg_flags"))
    value = (row.get("counted_as_amg_gene") or "").strip().lower()
    if value not in {"true", "false"}:
        raise ValueError(f"counted_as_amg_gene must be true or false, not {value!r}")
    return value == "true"


def amg_abundance_policy(rows):
    """The abundance policy the gene table's detection, samples and TPM come from (B4-D6).

    Every AMG table copies it, since all take these numbers from the matrix amg_evidence read;
    ``not_recorded`` for a gene table written before the column existed, empty without genes.
    """
    rows = list(rows)
    if rows and any("abundance_policy" not in row for row in rows):
        return "not_recorded"
    policies = {(row["abundance_policy"] or "").strip() for row in rows}
    if len(policies) > 1 or "" in policies:
        raise ValueError(
            f"AMG gene table names more than one or a blank abundance_policy: {sorted(policies)}"
        )
    return next(iter(policies), "")


def summarize_amg(amg, abundance, annotation, outdir):
    """AMG tier/KO carrier-vOTU abundance summaries.

    These are DNA-annotation and coverage descriptions, explicitly not
    expression and not ARG detection.  Empty-but-valid AMG inputs are handled
    truthfully: headers are written and a zero-count row is emitted; the
    manifest marks the branch as observed-with-zero-rows, never as fake
    success based on row count.

    ``amg_gene_count`` counts only genes with M and no non-metabolic flag
    (A/V/P/T); every candidate stays in ``candidate_gene_count`` and its flags
    stay in the gene table. The KO table has one row per single KO and
    evidence tier: its genes, carriers, positive samples and maximum TPM all
    come from the genes of that tier, so review carriers never enter a
    high-confidence row. Its carriers, positive samples and maximum TPM come
    from the genes counted as AMG genes (``counted_as_amg_gene``, decision
    B3-D5), counted in ``amg_gene_count``; ``gene_count`` counts every gene of
    the tier with that KO, flag-excluded ones included (B4-D16 item 3). A KO
    with no AMG gene in a tier has no row there. Both tables name the
    abundance policy the gene table's detection comes from (``abundance_policy``,
    B4-D6); the caller checks that ``abundance`` is that matrix.

    Returns the number of genes with a KO that entered the KO table and that were left out.
    """
    amg_rows = list(amg)
    scaffold_tiers = defaultdict(list)
    scaffold_kos = defaultdict(set)
    scaffold_counted = Counter()
    for row in amg_rows:
        scaffold = (row.get("scaffold") or "").strip()
        if not scaffold:
            raise ValueError("AMG row without scaffold")
        tier = (row.get("evidence_tier") or "").strip()
        if tier not in AMG_TIER_ORDER:
            raise ValueError(f"unknown AMG evidence_tier {tier!r} for {scaffold}")
        parse_float(row.get("max_tpm"), label=f"AMG max_tpm {scaffold}")
        parse_float(row.get("mean_tpm"), label=f"AMG mean_tpm {scaffold}")
        parse_float(row.get("sample_count"), label=f"AMG sample_count {scaffold}")
        scaffold_tiers[scaffold].append(tier)
        scaffold_counted[scaffold] += gene_counted_as_amg(row)
        scaffold_kos[scaffold].update(ko_ids(row.get("ko_id")))

    policy = amg_abundance_policy(amg_rows)
    tpm_by_sample_votu, sample_ids = read_abundance_index(abundance)
    annotation_votus = {
        (row.get("votu") or "").strip() for row in annotation if (row.get("votu") or "").strip()
    }

    carrier_rows = []
    for scaffold in sorted(scaffold_tiers):
        tiers = Counter(scaffold_tiers[scaffold])
        sample_values = [tpm_by_sample_votu[sid].get(scaffold, 0.0) for sid in sorted(sample_ids)]
        positive = sum(1 for value in sample_values if value > 0)
        present_in_abundance = any(scaffold in tpm_by_sample_votu[sid] for sid in sample_ids)
        carrier_rows.append(
            {
                "scaffold": scaffold,
                "in_annotation": "yes" if scaffold in annotation_votus else "no",
                "amg_gene_count": scaffold_counted[scaffold],
                "candidate_gene_count": len(scaffold_tiers[scaffold]),
                "high_confidence_gene_count": tiers["high_confidence"],
                "review_gene_count": tiers["review"],
                "not_supported_gene_count": tiers["not_supported"],
                "ko_count": len(scaffold_kos[scaffold]),
                "ko_ids": ";".join(sorted(scaffold_kos[scaffold])),
                "carrier_votu_in_abundance": "yes" if present_in_abundance else "no",
                "max_tpm_across_samples": fmt(max(sample_values, default=0.0)),
                "mean_tpm_across_samples": fmt(
                    sum(sample_values) / len(sample_values) if sample_values else 0.0
                ),
                "positive_sample_count": positive,
                "tier_status": (
                    "high_confidence"
                    if tiers["high_confidence"]
                    else "review"
                    if tiers["review"]
                    else "not_supported"
                ),
                "abundance_policy": policy,
            }
        )
    if not carrier_rows:
        carrier_rows.append(
            {
                "scaffold": "",
                "in_annotation": "",
                "amg_gene_count": 0,
                "candidate_gene_count": 0,
                "high_confidence_gene_count": 0,
                "review_gene_count": 0,
                "not_supported_gene_count": 0,
                "ko_count": 0,
                "ko_ids": "",
                "carrier_votu_in_abundance": "",
                "max_tpm_across_samples": "",
                "mean_tpm_across_samples": "",
                "positive_sample_count": 0,
                "tier_status": "",
                "abundance_policy": policy,
            }
        )
    write_tsv(
        outdir / "amg_risk.tsv",
        carrier_rows,
        [
            "scaffold",
            "in_annotation",
            "amg_gene_count",
            "high_confidence_gene_count",
            "review_gene_count",
            "not_supported_gene_count",
            "ko_count",
            "ko_ids",
            "carrier_votu_in_abundance",
            "max_tpm_across_samples",
            "mean_tpm_across_samples",
            "positive_sample_count",
            "tier_status",
            "candidate_gene_count",
            "abundance_policy",
        ],
    )

    # One aggregate per (single KO, tier). Carriers, positive samples and maximum TPM come from the genes
    # counted as AMG genes (B3-D5), counted in amg_gene_count; gene_count counts every gene of the tier
    # with the KO, flag-excluded ones included (B4-D16 item 3). Rows: KO and tier with an AMG gene.
    ko_agg = defaultdict(
        lambda: {"all_genes": 0, "genes": 0, "scaffolds": set(), "max_tpm": 0.0, "samples": set()}
    )
    ko_genes = Counter()
    for row in amg_rows:
        scaffold = row["scaffold"].strip()
        kos = ko_ids(row.get("ko_id"))
        counted = gene_counted_as_amg(row)
        if kos:
            ko_genes["counted" if counted else "not_counted"] += 1
        for ko in kos:
            ko_agg[ko, row["evidence_tier"].strip()]["all_genes"] += 1
        if not counted:
            continue
        sample_values = [tpm_by_sample_votu[sid].get(scaffold, 0.0) for sid in sorted(sample_ids)]
        for ko in kos:
            info = ko_agg[ko, row["evidence_tier"].strip()]
            info["genes"] += 1
            info["scaffolds"].add(scaffold)
            info["max_tpm"] = max(info["max_tpm"], max(sample_values, default=0.0))
            info["samples"].update(
                sid for sid in sample_ids if tpm_by_sample_votu[sid].get(scaffold, 0.0) > 0
            )
    ko_rows = []
    for ko, tier in sorted(ko_agg, key=lambda key: (key[0], AMG_TIER_ORDER.index(key[1]))):
        info = ko_agg[ko, tier]
        if not info["genes"]:
            continue
        ko_rows.append(
            {
                "ko_id": ko,
                "evidence_tier": tier,
                "gene_count": info["all_genes"],
                "amg_gene_count": info["genes"],
                "scaffold_count": len(info["scaffolds"]),
                "max_tpm_across_samples": fmt(info["max_tpm"]),
                "positive_sample_count": len(info["samples"]),
                "interpretation": "gene_count: every gene of the tier with the KO; carriers, samples and TPM: "
                "AMG genes only (counted_as_amg_gene, amg_gene_count); "
                "DNA annotation and coverage evidence; not expression or transfer proof",
                "abundance_policy": policy,
            }
        )
    if not ko_rows:
        ko_rows.append(
            {
                "ko_id": "",
                "evidence_tier": "",
                "gene_count": 0,
                "amg_gene_count": 0,
                "scaffold_count": 0,
                "max_tpm_across_samples": "",
                "positive_sample_count": 0,
                "interpretation": "no AMG genes with KO annotation",
                "abundance_policy": policy,
            }
        )
    write_tsv(
        outdir / "amg_ko_summary.tsv",
        ko_rows,
        [
            "ko_id",
            "evidence_tier",
            "gene_count",
            "amg_gene_count",
            "scaffold_count",
            "max_tpm_across_samples",
            "positive_sample_count",
            "interpretation",
            "abundance_policy",
        ],
    )
    return {
        "ko_summary_scope": "rows and their carriers, samples and TPM: genes with counted_as_amg_gene true, "
        "both tiers; gene_count: every gene of the tier with the KO",
        "ko_genes_in_summary": ko_genes["counted"],
        "ko_genes_not_counted_as_amg": ko_genes["not_counted"],
        "abundance_policy": policy,
    }


def summarize_amg_hosts(amg, consensus, outdir):
    """Describe AMG carriers against stored consensus rows."""
    # AMG carriers: vOTUs with at least one gene counted as AMG (decision B4-D7, audit V31); a vOTU whose
    # candidates all carry a non-metabolic flag (T, V, A or P only, or no M) is not one. The best tier is
    # over those genes; detection, positive samples and maximum TPM are the gene table's (one matrix, B4-D6).
    amg = list(amg)
    policy = amg_abundance_policy(amg)
    carriers = {}
    for row in amg:
        scaffold = (row.get("scaffold") or row.get("votu") or "").strip()
        if not scaffold or not gene_counted_as_amg(row):
            continue
        tier = (row.get("evidence_tier") or "").strip()
        if tier not in AMG_TIER_ORDER:
            raise ValueError(f"unknown AMG evidence_tier {tier!r} for {scaffold}")
        carrier = carriers.setdefault(scaffold, {"genes": 0, "tiers": set(), "row": row})
        carrier["genes"] += 1
        carrier["tiers"].add(tier)
    amg_hosts = []
    for row in consensus:
        carrier = carriers.get(row["votu"])
        if carrier is None:
            continue
        gene = carrier["row"]
        detected = (gene.get("detected_in_samples") or "").strip()
        if not detected and (gene.get("max_tpm") or "").strip():
            detected = str(
                (parse_float(gene["max_tpm"], label=f"AMG max_tpm {row['votu']}") or 0) > 0
            ).lower()
        amg_hosts.append(
            {
                "votu": row["votu"],
                "candidate_host": row["candidate_host_consensus"],
                "consensus_status": row["consensus_status"],
                "amg_evidence": "counted_as_amg_gene",
                "interpretation": "AMG carrier and candidate host are computational evidence; not expression or infection",
                "amg_gene_count": carrier["genes"],
                "best_evidence_tier": next(tier for tier in AMG_TIER_ORDER if tier in carrier["tiers"]),
                "detected_in_samples": detected,
                "positive_sample_count": (gene.get("sample_count") or "").strip(),
                "max_tpm_across_samples": (gene.get("max_tpm") or "").strip(),
                "abundance_policy": policy,
            }
        )
    write_tsv(
        outdir / "amg_host_summary.tsv",
        amg_hosts,
        [
            "votu",
            "candidate_host",
            "consensus_status",
            "amg_evidence",
            "interpretation",
            "amg_gene_count",
            "best_evidence_tier",
            "detected_in_samples",
            "positive_sample_count",
            "max_tpm_across_samples",
            "abundance_policy",
        ],
    )
