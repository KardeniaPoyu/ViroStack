"""Source-derived descriptive lifestyle and host summaries."""

import csv, math
import re
from pathlib import Path
from collections import Counter, defaultdict


# Values the tools write when they made no host prediction (PhaBOX "-", IMG/VR ";;;;;;").
NO_HOST = {"", "-", "NA", "na", "nan", "None", "Not found", "Unclassified"}


# Values PhaBOX writes in TYPE when it made no lifestyle call.
NO_LIFESTYLE = {"", "-", "NA", "na", "nan", "None"}


def lifestyle_or_unresolved(value):
    value = (value or "").strip()
    return "Unresolved" if value in NO_LIFESTYLE else value


def is_host_prediction(value):
    value = (value or "").strip()
    return bool(value) and value not in NO_HOST and value.strip(";").strip() != ""


def host_genus(value):
    """One comparable genus name for a host string of iPHoP, PhaBOX or IMG/VR, or "" for none.

    iPHoP and IMG/VR write lineages (GTDB or NCBI names, which differ above genus); PhaBOX writes
    ``genus:X`` or ``species:X Y``. GTDB subdivision suffixes are dropped (``Pseudomonas_E`` is
    ``Pseudomonas``), and so is NCBI's ``Candidatus`` prefix, which GTDB names do not carry
    (``species:Candidatus Pelagibacter ubique`` is ``Pelagibacter``). A string in no known format
    is compared as written. ``host_genus_names`` also gives the name as the tool wrote it.
    """
    return host_genus_names(value)[1]


CANDIDATUS = re.compile(r"^Candidatus(\s+|$)")
GTDB_SUFFIX = re.compile(r"_[A-Z]+$")


def host_genus_names(value):
    """(native genus, compared genus) of a host string, or ("", "") when it names no genus.

    The native genus is the genus as the tool wrote it (``Pseudomonas_E``, ``Candidatus Pelagibacter``);
    the compared genus drops the GTDB suffix and ``Candidatus`` (``host_genus``). Two different GTDB
    genera such as ``Pseudomonas_E`` and ``Pseudomonas`` therefore agree only after this step, which
    the host tables state (audit V14).
    """
    value = (value or "").strip()
    if not is_host_prediction(value):
        return "", ""

    def bare(name):
        return CANDIDATUS.sub("", name.strip())

    def named(native, genus):
        return (native, genus) if genus else ("", "")

    if "g__" in value:
        for part in value.split(";"):
            part = part.strip()
            if part.startswith("g__"):
                native = part[3:].strip()
                return named(native, GTDB_SUFFIX.sub("", bare(native)))
        return "", ""
    if value.startswith("genus:"):
        native = value[len("genus:") :].strip()
        return named(native, bare(native))
    if value.startswith("species:"):
        name = value[len("species:") :].strip()
        words = bare(name).split()
        if not words:
            return "", ""
        return ("Candidatus " if CANDIDATUS.match(name) else "") + words[0], words[0]
    # A host named at another rank (PhaBOX ``family:X``, a lineage that stops above genus) has no
    # genus to compare: it is listed as evidence but cannot agree or conflict at genus level.
    if re.match(r"^[A-Za-z_ ]+:", value) or re.search(r"(^|;)\s*[a-z]__", value):
        return "", ""
    return value, value


def genus_normalisation(native):
    """What turned a native genus into the compared one: ``none``, or the steps taken."""
    if not native:
        return ""
    steps = [
        step
        for step, pattern in (("candidatus_removed", CANDIDATUS), ("gtdb_suffix_removed", GTDB_SUFFIX))
        if pattern.search(native)
    ]
    return ";".join(steps) or "none"


def parse_float(value, *, label=""):
    """Strict numeric parse.  Returns None for blank/NA; raises on garbage or
    non-finite/negative values so they are never silently zeroed."""
    if value is None:
        return None
    text = str(value).strip()
    # Blank and explicit missing markers mean "absent", never a number.
    # Literal NaN/inf literals are NOT treated as missing: they are invalid.
    if text == "" or text in {"NA", "N/A", "-"}:
        return None
    try:
        parsed = float(text)
    except ValueError:
        raise ValueError(f"non-numeric value {value!r} in {label}") from None
    if not math.isfinite(parsed):
        raise ValueError(f"non-finite value {value!r} in {label}")
    if parsed < 0:
        raise ValueError(f"negative value {value!r} in {label}")
    return parsed


def fmt(value, digits=6):
    return "" if value is None else f"{value:.{digits}g}"


def write_tsv(path: Path, rows, fields):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def read_abundance_index(abundance):
    """LONG abundance -> {sample_id: {votu: tpm}} plus the sample id set.

    Raises on duplicate (sample_id, votu) rows and on invalid tpm values.
    """
    tpm_by_sample_votu = defaultdict(dict)
    sample_ids = set()
    for row in abundance:
        sid = (row.get("sample_id") or row.get("sample") or "").strip()
        votu = (row.get("votu") or "").strip()
        if not sid:
            raise ValueError("abundance row without sample_id")
        if not votu:
            raise ValueError("abundance row without votu")
        if votu in tpm_by_sample_votu[sid]:
            raise ValueError(f"duplicate abundance row for {sid}/{votu}")
        value = parse_float(row.get("tpm"), label=f"abundance tpm {sid}/{votu}")
        sample_ids.add(sid)
        tpm_by_sample_votu[sid][votu] = value
    return tpm_by_sample_votu, sample_ids


def check_votu_alignment(annotation_by_votu, tpm_by_sample_votu):
    """A vOTU in abundance but absent from annotation is a schema mismatch and
    is refused.  vOTUs in annotation that were breadth-filtered to zero in
    every sample are simply recorded as zero TPM, not dropped."""
    votus = set(annotation_by_votu)
    abundance_votus = {votu for sample in tpm_by_sample_votu.values() for votu in sample}
    extra = sorted(abundance_votus - votus)
    if extra:
        raise ValueError(f"abundance vOTUs absent from annotation: {', '.join(extra[:10])}")
    return votus


def summarize_lifestyle(annotation, abundance, outdir):
    """Per-sample lifestyle abundance including the unknown/unresolved
    denominator.  Uses phabox_lifestyle only (actual schema); unresolved values
    are kept as a separate row, never hidden."""
    annotation_by_votu = {}
    for row in annotation:
        votu = (row.get("votu") or "").strip()
        if not votu:
            raise ValueError("annotation row without votu")
        if votu in annotation_by_votu:
            raise ValueError(f"duplicate votu in annotation: {votu}")
        annotation_by_votu[votu] = row
    if not annotation_by_votu:
        raise ValueError("annotation table is empty; refusing to fabricate lifestyle rows")

    tpm_by_sample_votu, sample_ids = read_abundance_index(abundance)
    if not sample_ids:
        raise ValueError("abundance table has no sample rows")
    votus = check_votu_alignment(annotation_by_votu, tpm_by_sample_votu)

    lifestyle_by_votu = {
        votu: lifestyle_or_unresolved(row.get("phabox_lifestyle")) for votu, row in annotation_by_votu.items()
    }
    lifestyle_set = set(lifestyle_by_votu.values())
    votus_by_lifestyle = defaultdict(set)
    for votu, lifestyle in lifestyle_by_votu.items():
        votus_by_lifestyle[lifestyle].add(votu)

    lifestyle_samples = []
    for sid in sorted(sample_ids):
        per_lifestyle_tpm = {lifestyle: 0.0 for lifestyle in lifestyle_set}
        for votu in votus:
            per_lifestyle_tpm[lifestyle_by_votu[votu]] += tpm_by_sample_votu[sid].get(votu, 0.0)
        for lifestyle in sorted(lifestyle_set):
            present = votus_by_lifestyle[lifestyle] & set(tpm_by_sample_votu[sid])
            lifestyle_samples.append(
                {
                    "sample_id": sid,
                    "lifestyle": lifestyle,
                    "tpm_sum": fmt(per_lifestyle_tpm[lifestyle]),
                    "votu_count": len(present),
                    "denominator_votu_count": len(votus_by_lifestyle[lifestyle]),
                    "unresolved_denominator": "yes" if lifestyle == "Unresolved" else "no",
                    "evidence": "PhaBOX2_lifestyle_prediction" if lifestyle != "Unresolved" else "unresolved",
                }
            )

    write_tsv(
        outdir / "lifestyle_by_sample.tsv",
        lifestyle_samples,
        [
            "sample_id",
            "lifestyle",
            "tpm_sum",
            "votu_count",
            "denominator_votu_count",
            "unresolved_denominator",
            "evidence",
        ],
    )

    # Branch summary across samples: keep every lifestyle, including
    # Unresolved, so the denominator is never silently dropped.
    summary_rows = []
    for lifestyle in sorted(lifestyle_set):
        counts = [r for r in lifestyle_samples if r["lifestyle"] == lifestyle and float(r["tpm_sum"]) > 0]
        summary_rows.append(
            {
                "lifestyle": lifestyle,
                "votu_count": len(votus_by_lifestyle[lifestyle]),
                "sum_tpm_across_samples": fmt(
                    sum(float(r["tpm_sum"]) for r in lifestyle_samples if r["lifestyle"] == lifestyle)
                ),
                "positive_sample_links": len({r["sample_id"] for r in counts}),
                "evidence": "PhaBOX2_lifestyle_prediction" if lifestyle != "Unresolved" else "unresolved",
            }
        )
    write_tsv(
        outdir / "lifestyle_summary.tsv",
        summary_rows,
        [
            "lifestyle",
            "votu_count",
            "sum_tpm_across_samples",
            "positive_sample_links",
            "evidence",
        ],
    )


def summarize_host(annotation, abundance, outdir):
    """Source-separated host edges without discarding disagreements.

    Each source contributes its own edge rows: iPHoP (confidence score and
    method list), PhaBOX2 (CHERRY score), and IMG/VR (host taxonomy and
    method), and CrisprOpenDB (native level and rank, listed in parallel).  A vOTU may appear in more than one source; that is kept, not
    collapsed.  Aggregates are computed per (source, host) and never merge
    hosts across sources.
    """
    annotation_by_votu = {}
    for row in annotation:
        votu = (row.get("votu") or "").strip()
        if not votu:
            raise ValueError("annotation row without votu")
        if votu in annotation_by_votu:
            raise ValueError(f"duplicate votu in annotation: {votu}")
        annotation_by_votu[votu] = row
    tpm_by_sample_votu, sample_ids = read_abundance_index(abundance)
    votus = check_votu_alignment(annotation_by_votu, tpm_by_sample_votu)

    def max_tpm(votu):
        return max((sample.get(votu, 0.0) for sample in tpm_by_sample_votu.values()), default=0.0)

    edge_rows = []
    agg = defaultdict(lambda: {"votus": set(), "samples": set(), "max_tpm": 0.0})
    for votu, row in annotation_by_votu.items():
        candidates = []
        iphop_lineage = (row.get("iphop_host_lineage") or "").strip()
        if is_host_prediction(iphop_lineage):
            candidates.append(
                (
                    "iphop",
                    iphop_lineage,
                    (row.get("iphop_confidence_score") or "").strip(),
                    (row.get("iphop_methods") or "").strip(),
                )
            )
        phabox_host = (row.get("phabox_host") or "").strip()
        if is_host_prediction(phabox_host):
            candidates.append(
                (
                    "phabox2",
                    phabox_host,
                    (row.get("phabox_host_score") or "").strip(),
                    (row.get("phabox_host_method") or "").strip(),
                )
            )
        imgvr_host = (row.get("imgvr_host") or "").strip()
        if is_host_prediction(imgvr_host):
            candidates.append(("imgvr", imgvr_host, "", (row.get("imgvr_host_method") or "").strip()))

        crispr_host = (row.get("crispropendb_host") or "").strip()
        if crispr_host:
            # Parallel evidence: native level and rank travel in the method field.
            level = (row.get("crispropendb_native_level") or "").strip()
            rank = (row.get("crispropendb_host_rank") or "").strip()
            candidates.append(
                ("crispropendb", crispr_host, "", f"CrisprOpenDB;native_level={level};host_rank={rank}")
            )

        votu_max_tpm = max_tpm(votu)
        for source, host, score, method in candidates:
            edge_rows.append(
                {
                    "source": source,
                    "host": host,
                    "votu": votu,
                    "score": score,
                    "method": method,
                    "max_tpm": fmt(votu_max_tpm),
                }
            )
            key = (source, host)
            agg[key]["votus"].add(votu)
            agg[key]["max_tpm"] = max(agg[key]["max_tpm"], votu_max_tpm)
            agg[key]["samples"].update(
                sid for sid in sample_ids if tpm_by_sample_votu[sid].get(votu, 0.0) > 0
            )

    write_tsv(
        outdir / "host_coupling.tsv",
        edge_rows,
        [
            "source",
            "host",
            "votu",
            "score",
            "method",
            "max_tpm",
        ],
    )

    agg_rows = [
        {
            "source": source,
            "host": host,
            "votu_count": len(info["votus"]),
            "positive_sample_count": len(info["samples"]),
            "max_tpm": fmt(info["max_tpm"]),
            "evidence": "predicted_host; not confirmed infection",
        }
        for (source, host), info in sorted(agg.items())
    ]
    write_tsv(
        outdir / "host_coupling_aggregates.tsv",
        agg_rows,
        [
            "source",
            "host",
            "votu_count",
            "positive_sample_count",
            "max_tpm",
            "evidence",
        ],
    )


AMG_TIER_ORDER = ["high_confidence", "review", "not_supported"]
# One KEGG ortholog; DRAM joins several hits of one gene with commas (KOfam without --top_hit, KEGG).
KO_PATTERN = re.compile(r"(?<![A-Za-z0-9])K\d{5}(?!\d)")


def split_kos(value):
    """Single KOs of a ko_id cell, in order, each once; a composite string is never one KO."""
    return list(dict.fromkeys(KO_PATTERN.findall(value or "")))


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
        scaffold_kos[scaffold].update(split_kos(row.get("ko_id")))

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
        kos = split_kos(row.get("ko_id"))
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


def write_evidence_tables(annotation, abundance, outdir, amg=()):
    """Emit source-preserving lifestyle/host evidence and conservative consensus."""
    rows = []
    for r in annotation:
        v = (r.get("votu") or "").strip()
        if not v:
            continue
        life = (r.get("phabox_lifestyle") or "").strip()
        score = (r.get("phabox_lifestyle_score") or "").strip()
        label = life or "insufficient_evidence"
        if label.lower() in {"temperate", "lysogenic"}:
            label = "temperate"
        elif label.lower() in {"virulent", "lytic"}:
            label = "lytic"
        else:
            label = "insufficient_evidence"
        rows.append(
            {
                "votu": v,
                "tool": "PhaBOX2",
                "label": life,
                "score": score,
                "evidence": "embedded PhaTYP/PhaBOX2 result",
            }
        )
    write_tsv(outdir / "lifestyle_tool_evidence.tsv", rows, ["votu", "tool", "label", "score", "evidence"])
    cons = []
    for r in annotation:
        v = (r.get("votu") or "").strip()
        raw = (r.get("phabox_lifestyle") or "").strip()
        low = raw.lower()
        label = (
            "temperate"
            if low in {"temperate", "lysogenic"}
            else "lytic"
            if low in {"virulent", "lytic"}
            else "insufficient_evidence"
        )
        cons.append(
            {
                "votu": v,
                "consensus_label": label,
                "consensus_rule": "no_supported_source" if raw in NO_LIFESTYLE else "single_source_phabox2",
                "conflict_status": "not_assessed_without_independent_source",
                "checkv_quality": (r.get("checkv_quality") or r.get("quality") or ""),
            }
        )
    write_tsv(
        outdir / "lifestyle_consensus.tsv",
        cons,
        ["votu", "consensus_label", "consensus_rule", "conflict_status", "checkv_quality"],
    )
    hosts = []
    consensus = []
    # CrisprOpenDB is listed below as parallel evidence and never enters the consensus.
    for r in annotation:
        v = (r.get("votu") or "").strip()
        vals = []
        source_fields = (
            ("iphop", "iphop_host_lineage", "iphop_confidence_score"),
            ("phabox2", "phabox_host", "phabox_host_score"),
            ("imgvr", "imgvr_host", ""),
            ("imgvr", "imgvr_host_taxonomy", ""),
        )
        seen_sources = set()
        for source, key, score_key in source_fields:
            x = (r.get(key) or "").strip()
            if is_host_prediction(x) and (source, x) not in seen_sources:
                seen_sources.add((source, x))
                native, genus = host_genus_names(x)
                if genus:
                    vals.append((source, native, genus))
                hosts.append(
                    {
                        "votu": v,
                        "source": source,
                        "candidate_host": x,
                        "candidate_genus": genus,
                        "native_genus": native,
                        "genus_normalisation": genus_normalisation(native),
                        "score": (r.get(score_key) or "").strip(),
                        "counted_in_consensus": "true" if genus else "false",
                    }
                )
        crispr_host = (r.get("crispropendb_host") or "").strip()
        if crispr_host:
            hosts.append(
                {
                    "votu": v,
                    "source": "crispropendb",
                    "candidate_host": crispr_host,
                    "score": "",
                    "counted_in_consensus": "false",
                    "native_level": (r.get("crispropendb_native_level") or "").strip(),
                    "host_rank": (r.get("crispropendb_host_rank") or "").strip(),
                }
            )
        uniq = {genus for _, _, genus in vals}
        natives = {native for _, native, _ in vals}
        consensus.append(
            {
                "votu": v,
                "candidate_host_consensus": next(iter(uniq)) if len(uniq) == 1 else "",
                "consensus_status": "supported"
                if len(uniq) == 1 and vals
                else "conflicting"
                if len(uniq) > 1
                else "insufficient_evidence",
                # Tools, not records: one tool's two representations of a host count once (V14).
                "source_count": len({source for source, _, _ in vals}),
                "candidate_count": len(vals),
                "native_genera": ";".join(sorted({f"{source}:{native}" for source, native, _ in vals})),
                "native_genus_agreement": ""
                if len(uniq) != 1
                else "identical"
                if natives == uniq
                else "after_normalisation",
            }
        )
    write_tsv(
        outdir / "host_evidence.tsv",
        hosts,
        [
            "votu",
            "source",
            "candidate_host",
            "candidate_genus",
            "score",
            "counted_in_consensus",
            "native_level",
            "host_rank",
            "native_genus",
            "genus_normalisation",
        ],
    )
    write_tsv(
        outdir / "host_consensus.tsv",
        consensus,
        [
            "votu",
            "candidate_host_consensus",
            "consensus_status",
            "source_count",
            "candidate_count",
            "native_genera",
            "native_genus_agreement",
        ],
    )
    # Sankey-ready long data keeps each evidence path explicit; it is not a
    # causal host or infection assertion.
    ann_by = {r.get("votu", ""): r for r in annotation}
    sankey = []
    for row in consensus:
        v = row["votu"]
        tax = (ann_by.get(v, {}).get("consensus_family") or "Unclassified").strip() or "Unclassified"
        life = lifestyle_or_unresolved(ann_by.get(v, {}).get("phabox_lifestyle"))
        host = row["candidate_host_consensus"] or "Unresolved"
        sankey.append(
            {
                "votu": v,
                "virus_family": tax,
                "lifestyle": life,
                "candidate_host": host,
                "consensus_status": row["consensus_status"],
                "interpretation": "computational candidate-host path; not confirmed infection",
            }
        )
    write_tsv(
        outdir / "host_sankey.tsv",
        sankey,
        ["votu", "virus_family", "lifestyle", "candidate_host", "consensus_status", "interpretation"],
    )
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
