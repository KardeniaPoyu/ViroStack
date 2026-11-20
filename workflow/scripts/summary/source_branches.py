"""Source-derived descriptive lifestyle and host summaries."""

import csv
import math
import re
import sys
from pathlib import Path
from collections import Counter, defaultdict

# KO cells are read with the parser read_dramv and the KEGG tables use (audit V45).
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from lib.cells import ko_ids  # noqa: E402


# Values the tools write when they made no host prediction (PhaBOX "-", IMG/VR ";;;;;;").
NO_HOST = {"", "-", "NA", "na", "nan", "None", "Not found", "Unclassified"}


# Values PhaBOX writes in TYPE when it made no lifestyle call.
NO_LIFESTYLE = {"", "-", "NA", "na", "nan", "None"}


def lifestyle_or_unresolved(value):
    return _lifestyle_owner().lifestyle_or_unresolved(value)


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
    return _lifestyle_owner().summarize_lifestyle(annotation, abundance, outdir)


def summarize_host(annotation, abundance, outdir):
    return _host_owner().summarize_host(annotation, abundance, outdir)


AMG_TIER_ORDER = ["high_confidence", "review", "not_supported"]


def counted_as_amg(flags):
    """M and none of the non-metabolic flags A/V/P/T (as build_joint_amg_evidence.counted_as_amg)."""
    flags = flags or ""
    return "M" in flags and not set(flags) & set("AVPT")


def gene_counted_as_amg(row):
    from control.module_hooks import load_hooks

    owner = load_hooks(Path(__file__).resolve().parents[3] / "modules/amg_summary/scripts/amg_tables.py")
    return owner.gene_counted_as_amg(row)


def amg_abundance_policy(rows):
    from control.module_hooks import load_hooks

    owner = load_hooks(Path(__file__).resolve().parents[3] / "modules/amg_summary/scripts/amg_tables.py")
    return owner.amg_abundance_policy(rows)


def summarize_amg(amg, abundance, annotation, outdir):
    from control.module_hooks import load_hooks

    owner = load_hooks(Path(__file__).resolve().parents[3] / "modules/amg_summary/scripts/amg_tables.py")
    return owner.summarize_amg(amg, abundance, annotation, outdir)


def write_evidence_tables(annotation, abundance, outdir, amg=()):
    """Emit source-preserving lifestyle/host evidence and conservative consensus."""
    _lifestyle_owner().write_lifestyle_evidence(annotation, outdir)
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


def _lifestyle_owner():
    from control.module_hooks import load_hooks

    root = Path(__file__).resolve().parents[3]
    return load_hooks(root / "modules/lifestyle_summary/scripts/build.py")


def _host_owner():
    from control.module_hooks import load_hooks

    root = Path(__file__).resolve().parents[3]
    return load_hooks(root / "modules/host_summary/scripts/summarize.py")
