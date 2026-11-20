"""The existing lifestyle calculations, independent of the merged summary."""

import csv
import math
from collections import defaultdict
from pathlib import Path


LIFESTYLE_FIELDS = [
    "sample_id",
    "lifestyle",
    "tpm_sum",
    "votu_count",
    "denominator_votu_count",
    "unresolved_denominator",
    "evidence",
]


LIFESTYLE_SUMMARY_FIELDS = [
    "lifestyle",
    "votu_count",
    "sum_tpm_across_samples",
    "positive_sample_links",
    "evidence",
]


NO_LIFESTYLE = {"", "-", "NA", "na", "nan", "None"}


def lifestyle_or_unresolved(value):
    value = (value or "").strip()
    return "Unresolved" if value in NO_LIFESTYLE else value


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
        detected = dict.fromkeys(lifestyle_set, 0)
        sample_tpm = tpm_by_sample_votu[sid]
        for votu in votus:
            lifestyle = lifestyle_by_votu[votu]
            tpm = sample_tpm.get(votu, 0.0)
            per_lifestyle_tpm[lifestyle] += tpm
            if tpm > 0:
                detected[lifestyle] += 1
        for lifestyle in sorted(lifestyle_set):
            lifestyle_samples.append(
                {
                    "sample_id": sid,
                    "lifestyle": lifestyle,
                    "tpm_sum": fmt(per_lifestyle_tpm[lifestyle]),
                    "votu_count": detected[lifestyle],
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


def write_lifestyle_evidence(annotation, outdir):
    """Emit the existing per-vOTU lifestyle source and consensus tables."""
    rows = []
    for r in annotation:
        v = (r.get("votu") or "").strip()
        if not v:
            continue
        life = (r.get("phabox_lifestyle") or "").strip()
        score = (r.get("phabox_lifestyle_score") or "").strip()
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
