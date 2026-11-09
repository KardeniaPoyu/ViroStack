"""Source-derived descriptive lifestyle and host summaries."""
import csv,math
from pathlib import Path
from collections import defaultdict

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
        votu: (row.get("phabox_lifestyle") or "Unresolved").strip() or "Unresolved"
        for votu, row in annotation_by_votu.items()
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
            lifestyle_samples.append({
                "sample_id": sid,
                "lifestyle": lifestyle,
                "tpm_sum": fmt(per_lifestyle_tpm[lifestyle]),
                "votu_count": len(present),
                "denominator_votu_count": len(votus_by_lifestyle[lifestyle]),
                "unresolved_denominator": "yes" if lifestyle == "Unresolved" else "no",
                "evidence": "PhaBOX2_lifestyle_prediction" if lifestyle != "Unresolved" else "unresolved",
            })

    write_tsv(outdir / "lifestyle_by_sample.tsv", lifestyle_samples, [
        "sample_id", "lifestyle", "tpm_sum", "votu_count", "denominator_votu_count",
        "unresolved_denominator", "evidence",
    ])

    # Branch summary across samples: keep every lifestyle, including
    # Unresolved, so the denominator is never silently dropped.
    summary_rows = []
    for lifestyle in sorted(lifestyle_set):
        counts = [
            r for r in lifestyle_samples
            if r["lifestyle"] == lifestyle and float(r["tpm_sum"]) > 0
        ]
        summary_rows.append({
            "lifestyle": lifestyle,
            "votu_count": len(votus_by_lifestyle[lifestyle]),
            "sum_tpm_across_samples": fmt(sum(float(r["tpm_sum"]) for r in lifestyle_samples if r["lifestyle"] == lifestyle)),
            "positive_sample_links": len({r["sample_id"] for r in counts}),
            "evidence": "PhaBOX2_lifestyle_prediction" if lifestyle != "Unresolved" else "unresolved",
        })
    write_tsv(outdir / "lifestyle_summary.tsv", summary_rows, [
        "lifestyle", "votu_count", "sum_tpm_across_samples", "positive_sample_links", "evidence",
    ])


def summarize_host(annotation, abundance, outdir):
    """Source-separated host edges without discarding disagreements.

    Each source contributes its own edge rows: iPHoP (confidence score and
    method list), PhaBOX2 (CHERRY score), and IMG/VR (host taxonomy and
    method).  A vOTU may appear in more than one source; that is kept, not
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
        if iphop_lineage:
            candidates.append(("iphop", iphop_lineage,
                               (row.get("iphop_confidence_score") or "").strip(),
                               (row.get("iphop_methods") or "").strip()))
        phabox_host = (row.get("phabox_host") or "").strip()
        if phabox_host:
            candidates.append(("phabox2", phabox_host,
                               (row.get("phabox_host_score") or "").strip(),
                               (row.get("phabox_host_method") or "").strip()))
        imgvr_host = (row.get("imgvr_host") or "").strip()
        if imgvr_host:
            candidates.append(("imgvr", imgvr_host, "",
                               (row.get("imgvr_host_method") or "").strip()))

        votu_max_tpm = max_tpm(votu)
        for source, host, score, method in candidates:
            edge_rows.append({
                "source": source, "host": host, "votu": votu,
                "score": score, "method": method, "max_tpm": fmt(votu_max_tpm),
            })
            key = (source, host)
            agg[key]["votus"].add(votu)
            agg[key]["max_tpm"] = max(agg[key]["max_tpm"], votu_max_tpm)
            agg[key]["samples"].update(
                sid for sid in sample_ids if tpm_by_sample_votu[sid].get(votu, 0.0) > 0
            )

    write_tsv(outdir / "host_coupling.tsv", edge_rows, [
        "source", "host", "votu", "score", "method", "max_tpm",
    ])

    agg_rows = [{
        "source": source, "host": host,
        "votu_count": len(info["votus"]),
        "positive_sample_count": len(info["samples"]),
        "max_tpm": fmt(info["max_tpm"]),
        "evidence": "predicted_host; not confirmed infection",
    } for (source, host), info in sorted(agg.items())]
    write_tsv(outdir / "host_coupling_aggregates.tsv", agg_rows, [
        "source", "host", "votu_count", "positive_sample_count", "max_tpm", "evidence",
    ])
