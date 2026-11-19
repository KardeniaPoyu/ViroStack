"""Source-derived table parsing and taxonomy-priority functions."""

import csv
from pathlib import Path

RANKS = ["realm", "kingdom", "phylum", "class", "order", "family", "genus"]
PREFIX_TO_RANK = {
    "r__": "realm",
    "k__": "kingdom",
    "p__": "phylum",
    "c__": "class",
    "o__": "order",
    "f__": "family",
    "g__": "genus",
}


def parse_imgvr_taxonomy(tax):
    out = {r: "Unclassified" for r in RANKS}
    if not tax or tax.strip() in {"", "NA", "nan"}:
        return out
    last = "Unclassified"
    for raw in tax.split(";"):
        item = raw.strip()
        if not item:
            continue
        rank = None
        name = item
        for prefix, r in PREFIX_TO_RANK.items():
            if item.startswith(prefix):
                rank = r
                name = item[len(prefix) :] or "Unclassified"
                break
        if rank:
            out[rank] = name
            last = name
    # Fill missing lower levels with nearest higher classification + _Unclassified.
    nearest = "Unclassified"
    for r in RANKS:
        if out[r] != "Unclassified":
            nearest = out[r]
        elif nearest != "Unclassified":
            out[r] = f"{nearest}_Unclassified"
    return out


def split_multi(value):
    if not value:
        return []
    return [x for x in value.replace(",", ";").split(";") if x and x not in {"-", "NA", "nan"}]


def read_dramv(path):
    path = Path(path)
    if not path.exists():
        return {}

    agg = {}
    with path.open(newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            votu = row.get("scaffold", "")
            if not votu:
                continue
            rec = agg.setdefault(
                votu,
                {
                    "dramv_gene_count": 0,
                    "dramv_ko_count": 0,
                    "dramv_pfam_count": 0,
                    "dramv_cazy_count": 0,
                    "dramv_flagged_gene_count": 0,
                    "dramv_metabolic_gene_count": 0,
                    "dramv_amg_gene_count": 0,
                    "dramv_transposon_count": 0,
                    "dramv_rank_counts": {},
                    "dramv_ko_ids": set(),
                    "dramv_kegg_hits": set(),
                    "dramv_pfam_hits": set(),
                    "dramv_cazy_ids": set(),
                    "dramv_amg_flags": set(),
                },
            )
            rec["dramv_gene_count"] += 1

            ko_id = row.get("ko_id", "")
            if ko_id:
                rec["dramv_ko_ids"].add(ko_id)
            kegg_hit = row.get("kegg_hit", "")
            if kegg_hit:
                rec["dramv_kegg_hits"].add(kegg_hit)

            for pfam in split_multi(row.get("pfam_hits", "")):
                rec["dramv_pfam_hits"].add(pfam)
            for cazy in split_multi(row.get("cazy_ids", "")):
                rec["dramv_cazy_ids"].add(cazy)

            rank = row.get("rank", "")
            if rank:
                rec["dramv_rank_counts"][rank] = rec["dramv_rank_counts"].get(rank, 0) + 1

            # Three nested gene sets (decision B4-D7, audit V31): flagged (any DRAM-v flag other than F
            # alone, the AMG candidates), metabolic (M), counted as AMG (M and none of the non-metabolic
            # flags A/V/P/T, as amg_evidence's counted_as_amg_gene).
            amg_flags = row.get("amg_flags", "")
            if amg_flags and amg_flags != "F":
                rec["dramv_flagged_gene_count"] += 1
                rec["dramv_amg_flags"].add(amg_flags)
            if "M" in amg_flags:
                rec["dramv_metabolic_gene_count"] += 1
                if not set(amg_flags) & set("AVPT"):
                    rec["dramv_amg_gene_count"] += 1

            if (row.get("is_transposon", "") or "").lower() == "true":
                rec["dramv_transposon_count"] += 1

    for rec in agg.values():
        rec["dramv_ko_count"] = len(rec["dramv_ko_ids"])
        rec["dramv_pfam_count"] = len(rec["dramv_pfam_hits"])
        rec["dramv_cazy_count"] = len(rec["dramv_cazy_ids"])
        rec["dramv_rank_summary"] = ";".join(
            f"{rank}:{count}" for rank, count in sorted(rec["dramv_rank_counts"].items())
        )
        for key in [
            "dramv_ko_ids",
            "dramv_kegg_hits",
            "dramv_pfam_hits",
            "dramv_cazy_ids",
            "dramv_amg_flags",
        ]:
            rec[key] = ";".join(sorted(rec[key]))
        del rec["dramv_rank_counts"]
    return agg


def parse_iphop_lineage(lineage):
    out = {r: "Unclassified" for r in ["domain", "phylum", "class", "order", "family", "genus"]}
    if not lineage:
        return out
    prefix_to_rank = {
        "d__": "domain",
        "p__": "phylum",
        "c__": "class",
        "o__": "order",
        "f__": "family",
        "g__": "genus",
    }
    for part in lineage.split(";"):
        part = part.strip()
        for prefix, rank in prefix_to_rank.items():
            if part.startswith(prefix):
                value = part[len(prefix) :].strip()
                if value:
                    out[rank] = value
    return out


def read_iphop(path):
    """iPHoP genus predictions per vOTU: the highest-confidence one, plus every candidate.

    iPHoP lists one row per candidate host genus (several per virus, best first). The host columns
    take the highest confidence score (ties: iPHoP's order); ``iphop_candidates`` keeps every
    candidate with its score and ``iphop_shared_lineage`` the ranks on which all candidates agree.
    Before 2026-11-17 the last row was kept, which is iPHoP's lowest-scoring candidate.
    """
    path = Path(path)
    if not path.exists():
        return {}
    candidates = {}
    with path.open(newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            votu = row.get("Virus", "")
            if votu:
                candidates.setdefault(votu, []).append(row)
    out = {}
    for votu, rows in candidates.items():
        best = max(enumerate(rows), key=lambda item: (iphop_score(item[1]), -item[0]))[1]
        lineage = best.get("Host genus", "")
        rec = {
            "iphop_host_lineage": lineage,
            "iphop_confidence_score": best.get("Confidence score", ""),
            "iphop_methods": best.get("List of methods", ""),
            "iphop_aai_closest_ref": best.get("AAI to closest RaFAH reference", ""),
            "iphop_candidate_count": str(len(rows)),
            "iphop_candidates": " | ".join(
                f"{row.get('Host genus', '')} ({row.get('Confidence score', '')})" for row in rows
            ),
            "iphop_shared_lineage": shared_lineage([row.get("Host genus", "") for row in rows]),
        }
        for rank, value in parse_iphop_lineage(lineage).items():
            rec[f"iphop_host_{rank}"] = value
        out[votu] = rec
    return out


def iphop_score(row):
    try:
        return float(row.get("Confidence score", ""))
    except ValueError:
        return float("-inf")


def shared_lineage(lineages):
    """The leading ranks every lineage has in common (``d__X;p__Y``), or empty."""
    parts = [[part.strip() for part in lineage.split(";")] for lineage in lineages if lineage]
    if not parts:
        return ""
    shared = []
    for ranks in zip(*parts):
        if len(set(ranks)) != 1:
            break
        shared.append(ranks[0])
    return ";".join(shared)


CRISPROPENDB_STATUSES = (
    "predicted",
    "unresolved_host",
    "no_spacer_match_at_threshold",
    "no_alignment_hit_reported",
)


def read_crispropendb(path):
    """Per-vOTU CrisprOpenDB evidence; the method-specific row status is kept verbatim.

    ``crispropendb_host`` is set only for rows the method reports as predicted, so an
    unresolved or absent prediction never looks like a host.
    """
    out = {}
    with Path(path).open(newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            votu = row.get("virus_id", "")
            status = row.get("status", "")
            if not votu or votu in out:
                raise ValueError("Duplicate or missing CrisprOpenDB virus_id")
            if status not in CRISPROPENDB_STATUSES:
                raise ValueError(f"Unknown CrisprOpenDB row status: {status!r}")
            predicted = status == "predicted"
            if predicted and not row.get("host"):
                raise ValueError("Predicted CrisprOpenDB row without a host")
            out[votu] = {
                "crispropendb_host": row["host"] if predicted else "",
                "crispropendb_native_level": row.get("native_level", ""),
                "crispropendb_host_rank": row.get("host_rank", "") if predicted else "",
                "crispropendb_status": status,
            }
    return out


def protein_to_votu(query, base_to_votu):
    base = query.rsplit("_", 1)[0] if "_" in query else query
    return base_to_votu.get(base, base)


def read_eggnog(path, base_to_votu):
    path = Path(path)
    if not path.exists():
        return {}
    agg = {}
    fields = []
    with path.open(newline="") as fh:
        for raw in fh:
            raw = raw.rstrip("\n")
            if not raw:
                continue
            if raw.startswith("##"):
                continue
            if raw.startswith("#query"):
                fields = raw.lstrip("#").split("\t")
                continue
            if raw.startswith("#") or not fields:
                continue
            vals = raw.split("\t")
            if len(vals) < len(fields):
                vals += [""] * (len(fields) - len(vals))
            row = dict(zip(fields, vals))
            votu = protein_to_votu(row.get("query", ""), base_to_votu)
            if not votu:
                continue
            rec = agg.setdefault(
                votu,
                {
                    "eggnog_gene_count": 0,
                    "eggnog_cog_categories": set(),
                    "eggnog_preferred_names": set(),
                    "eggnog_go_terms": set(),
                    "eggnog_ec": set(),
                    "eggnog_ko": set(),
                    "eggnog_pathways": set(),
                    "eggnog_modules": set(),
                    "eggnog_reactions": set(),
                    "eggnog_cazy": set(),
                    "eggnog_pfam": set(),
                },
            )
            rec["eggnog_gene_count"] += 1
            for cat in row.get("COG_category", ""):
                if cat not in {"", "-", " "}:
                    rec["eggnog_cog_categories"].add(cat)
            for key, col in [
                ("eggnog_preferred_names", "Preferred_name"),
                ("eggnog_go_terms", "GOs"),
                ("eggnog_ec", "EC"),
                ("eggnog_ko", "KEGG_ko"),
                ("eggnog_pathways", "KEGG_Pathway"),
                ("eggnog_modules", "KEGG_Module"),
                ("eggnog_reactions", "KEGG_Reaction"),
                ("eggnog_cazy", "CAZy"),
                ("eggnog_pfam", "PFAMs"),
            ]:
                for item in split_multi(row.get(col, "")):
                    rec[key].add(item)

    for rec in agg.values():
        rec["eggnog_cog_category_count"] = len(rec["eggnog_cog_categories"])
        rec["eggnog_ko_count"] = len(rec["eggnog_ko"])
        rec["eggnog_ec_count"] = len(rec["eggnog_ec"])
        rec["eggnog_pfam_count"] = len(rec["eggnog_pfam"])
        rec["eggnog_cazy_count"] = len(rec["eggnog_cazy"])
        for key in [
            "eggnog_cog_categories",
            "eggnog_preferred_names",
            "eggnog_go_terms",
            "eggnog_ec",
            "eggnog_ko",
            "eggnog_pathways",
            "eggnog_modules",
            "eggnog_reactions",
            "eggnog_cazy",
            "eggnog_pfam",
        ]:
            rec[key] = ";".join(sorted(rec[key]))
    return agg


def parse_genomad_lineage(lineage):
    # geNomAD lineage: Viruses;Duplodnaviria;Heunggongvirae;Uroviricota;Caudoviricetes;;
    vals = [x.strip() for x in (lineage or "").split(";")]
    vals = vals[1:] if vals and vals[0] == "Viruses" else vals
    out = {r: "Unclassified" for r in RANKS}
    for rank, value in zip(RANKS, vals):
        if value:
            out[rank] = value
    nearest = "Unclassified"
    for r in RANKS:
        if out[r] != "Unclassified":
            nearest = out[r]
        elif nearest != "Unclassified":
            out[r] = f"{nearest}_Unclassified"
    return out


def parse_phabox_lineage(lineage):
    # PhaBOX: acellular root:Viruses;realm:Duplodnaviria;...;genus:Rauchvirus
    out = {r: "" for r in RANKS}
    if not lineage or lineage in {"-", "filtered", "no hits to database"}:
        return out
    mapping = {
        "realm": "realm",
        "kingdom": "kingdom",
        "phylum": "phylum",
        "class": "class",
        "order": "order",
        "family": "family",
        "genus": "genus",
    }
    for part in lineage.split(";"):
        if ":" not in part:
            continue
        k, v = part.split(":", 1)
        k = k.strip()
        v = v.strip()
        if k in mapping and v:
            out[mapping[k]] = v
    return out


def fasta_lengths(path: Path):
    lengths = {}
    name = None
    length = 0
    with path.open() as handle:
        for raw_line in handle:
            line = raw_line.rstrip("\n")
            if line.startswith(">"):
                if name is not None:
                    lengths[name] = length
                name = line[1:].split()[0]
                length = 0
            else:
                length += len(line.strip())
    if name is not None:
        lengths[name] = length
    return lengths


def read_manifest(path: Path):
    with path.open(newline="") as handle:
        return {row["joint_id"]: row for row in csv.DictReader(handle, delimiter="\t")}


def read_clusters(path: Path, manifest):
    clusters = {}
    with path.open() as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t", 1)
            representative = fields[0]
            members = fields[1].split(",") if len(fields) > 1 and fields[1] else [representative]
            samples = sorted(
                {
                    manifest[member].get("sample") or manifest[member].get("sample_id", "")
                    for member in members
                    if member in manifest
                }
                - {""}
            )
            clusters[representative] = {
                "cluster_member_count": len(members),
                "cluster_source_sample_count": len(samples),
                "cluster_source_samples": ";".join(samples),
            }
    return clusters


def read_genomad(path: Path):
    out = {}
    with path.open(newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            votu = row.get("seq_name", "")
            if not votu:
                continue
            if votu in out:
                raise ValueError(f"Duplicate geNomad seq_name: {votu}")
            rec = {
                "genomad_lineage": row.get("lineage", ""),
                "genomad_agreement": row.get("agreement", ""),
                "genomad_taxid": row.get("taxid", ""),
            }
            for rank, value in parse_genomad_lineage(row.get("lineage", "")).items():
                rec[f"genomad_{rank}"] = value
            out[votu] = rec
    return out


def read_phabox(path: Path):
    out = {}
    with path.open(newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            votu = row.get("Accession", "")
            if not votu:
                continue
            if votu in out:
                raise ValueError(f"Duplicate PhaBOX Accession: {votu}")
            rec = {
                "phabox_lineage": row.get("Lineage", ""),
                "phabox_genus": row.get("Genus", ""),
                "phabox_genus_cluster": row.get("GenusCluster", ""),
                "phabox_lifestyle": row.get("TYPE", ""),
                "phabox_lifestyle_score": row.get("PhaTYPScore", ""),
                "phabox_host": row.get("Host", ""),
                "phabox_host_score": row.get("CHERRYScore", ""),
                "phabox_host_method": row.get("Method", ""),
                "phabox_host_ncbi_lineage": row.get("Host_NCBI_lineage", ""),
                "phabox_host_gtdb_lineage": row.get("Host_GTDB_lineage", ""),
            }
            for rank, value in parse_phabox_lineage(row.get("Lineage", "")).items():
                rec[f"phabox_{rank}"] = value or "Unclassified"
            out[votu] = rec
    return out


def imgvr_passes(pident, qcov, identity_percent, query_coverage_percent):
    """The IMG/VR rule of the taxonomy priority: identity and query coverage both at their thresholds."""
    return pident >= identity_percent and qcov * 100 >= query_coverage_percent


def imgvr_pair(rows):
    """Identity and coverage of one vOTU/subject pair over all of its HSPs, each query base used once.

    HSPs are taken in a fixed order (bitscore descending, then length descending, then qstart, sstart);
    an HSP adds only the query positions no earlier HSP of the pair covered, and its identity is
    weighted by those positions, so a duplicated or overlapping HSP never counts its bases twice.
    The table has no alignment strings (BLAST ``btop``), so an HSP's identity is applied evenly over
    the query positions it adds, and only query positions are made unique: two query regions aligned
    to one subject region both count (the subject span is merged for ``scov`` only).
    """
    ordered = sorted(
        rows,
        key=lambda row: (-float(row[11]), -float(row[3]), min(int(row[6]), int(row[7])), int(row[8])),
    )
    used, weighted, weight = [], 0.0, 0
    for row in ordered:
        left, right = sorted((int(row[6]), int(row[7])))
        new = (right - left + 1) - overlap(used, left, right)
        used.append((left, right))
        weighted += float(row[2]) * new
        weight += new
    qlen, slen = float(rows[0][12]), float(rows[0][13])
    return {
        "pident": weighted / weight if weight else 0.0,
        "qcov": merged_span([(row[6], row[7]) for row in rows]) / qlen if qlen else 0.0,
        "scov": merged_span([(row[8], row[9]) for row in rows]) / slen if slen else 0.0,
        "top": max(float(row[11]) for row in rows),
    }


def overlap(intervals, left, right):
    """Positions of [left, right] already inside the union of ``intervals``."""
    clipped = [(max(a, left), min(b, right)) for a, b in intervals if a <= right and b >= left]
    return merged_span(clipped) if clipped else 0


def best_imgvr_hits(path: Path, min_pident=70.0, identity_percent=95.0, query_coverage_percent=85.0):
    """Each vOTU's designated best IMG/VR subject, and whether any subject meets the thresholds.

    The designated best subject is the one with the highest-scoring single HSP (ties: identity, then
    length, then order); its columns (``imgvr_uvig`` ... ``imgvr_bitscore``) are what the taxonomy
    priority reads. BLAST often splits one alignment into several HSPs, so query and subject coverage
    are the merged span of the pair's HSPs and identity is weighted by the query bases each HSP adds
    (``imgvr_pair``). Every subject is measured the same way: ``imgvr_best_target_qualifies`` says
    whether the designated subject meets ``identity_percent`` and ``query_coverage_percent``,
    ``imgvr_any_target_qualifies`` whether any subject does (``imgvr_qualifying_target_count`` of
    them; ``imgvr_qualifying_uvig`` the one with the highest single HSP). Before 2026-11-17 the
    best HSP's length was the coverage; before 2026-11-19 overlapping HSPs counted their shared
    query bases twice in the identity (audit V13).
    """
    hsps = {}
    with path.open() as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 14 or float(fields[2]) < min_pident:
                continue
            hsps.setdefault(fields[0], []).append(fields)
    best = {}
    for votu, rows in hsps.items():
        top = max(
            enumerate(rows),
            key=lambda item: (float(item[1][11]), float(item[1][2]), float(item[1][3]), -item[0]),
        )[1]
        subject = top[1]
        by_subject = {}
        for row in rows:
            by_subject.setdefault(row[1], []).append(row)
        pairs = {name: imgvr_pair(same) for name, same in by_subject.items()}
        passing = [
            name
            for name, pair in pairs.items()
            if imgvr_passes(pair["pident"], pair["qcov"], identity_percent, query_coverage_percent)
        ]
        # The qualifying subject named is the one with the highest single HSP (ties: first listed).
        order = list(by_subject)
        first = max(passing, key=lambda name: (pairs[name]["top"], -order.index(name)), default="")
        chosen = pairs[subject]
        best[votu] = {
            "imgvr_uvig": subject.split("|", 1)[0],
            "imgvr_subject": subject,
            "imgvr_pident": chosen["pident"],
            "imgvr_qcov": chosen["qcov"],
            "imgvr_scov": chosen["scov"],
            "imgvr_evalue": top[10],
            "imgvr_bitscore": float(top[11]),
            "imgvr_best_target_qualifies": "true" if subject in passing else "false",
            "imgvr_any_target_qualifies": "true" if passing else "false",
            "imgvr_qualifying_target_count": len(passing),
            "imgvr_qualifying_uvig": first.split("|", 1)[0],
        }
    return best


def merged_span(intervals):
    """Positions covered by 1-based inclusive intervals (either orientation), overlaps counted once."""
    spans = sorted((min(int(a), int(b)), max(int(a), int(b))) for a, b in intervals)
    total, start, end = 0, None, None
    for left, right in spans:
        if start is None or left > end + 1:
            total += 0 if start is None else end - start + 1
            start, end = left, right
        else:
            end = max(end, right)
    return total + (0 if start is None else end - start + 1)


def imgvr_metadata(path: Path, wanted):
    found = {}
    with path.open(newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            uvig = row.get("UVIG", "")
            if uvig in wanted:
                found[uvig] = row
    return found


def choose_consensus(rec, identity_percent=95.0, query_coverage_percent=85.0):
    """One taxonomy per vOTU: IMG/VR above both thresholds, else geNomad, else PhaBOX2.

    The order is a priority, not a comparison of depth: geNomad wins whenever it names a class, even
    when its family is ``CLASS_Unclassified`` and PhaBOX names a family. ``consensus_rank_evidence``
    reports that case; the priority itself is the owner's to change (audit V13).
    """
    try:
        strict_imgvr = imgvr_passes(
            float(rec.get("imgvr_pident") or 0),
            float(rec.get("imgvr_qcov") or 0),
            identity_percent,
            query_coverage_percent,
        )
    except ValueError:
        strict_imgvr = False
    if strict_imgvr and rec.get("imgvr_lineage"):
        return "IMGVR_strict", "high", parse_imgvr_taxonomy(rec["imgvr_lineage"])
    if rec.get("genomad_class", "Unclassified") != "Unclassified":
        return "geNomAD", "medium", {rank: rec.get(f"genomad_{rank}", "Unclassified") for rank in RANKS}
    if rec.get("phabox_family", "Unclassified") != "Unclassified":
        return "PhaBOX2", "medium", {rank: rec.get(f"phabox_{rank}", "Unclassified") for rank in RANKS}
    return "unclassified", "low", {rank: "Unclassified" for rank in RANKS}


def finest_rank(taxonomy):
    """The lowest rank a taxonomy names (``Unclassified`` and ``X_Unclassified`` name nothing), or ""."""
    named = [
        rank
        for rank in RANKS
        if (taxonomy.get(rank) or "Unclassified") != "Unclassified"
        and not str(taxonomy.get(rank)).endswith("_Unclassified")
    ]
    return named[-1] if named else ""


def consensus_rank_evidence(rec, chosen, identity_percent=95.0, query_coverage_percent=85.0):
    """The rank the chosen taxonomy reaches, and the other usable sources that reach a lower rank.

    A source is usable when the priority could pick it: IMG/VR above both thresholds with a lineage,
    geNomad with a class, PhaBOX with a family. Example: geNomad ``Caudoviricetes`` with an
    unclassified family is chosen over a PhaBOX family; ``consensus_rank`` is then ``class`` and
    ``consensus_finer_rank_sources`` ``PhaBOX2:family``. Nothing here changes the chosen taxonomy.
    """
    candidates = {}
    try:
        strict = imgvr_passes(
            float(rec.get("imgvr_pident") or 0),
            float(rec.get("imgvr_qcov") or 0),
            identity_percent,
            query_coverage_percent,
        )
    except ValueError:
        strict = False
    if strict and rec.get("imgvr_lineage"):
        candidates["IMGVR_strict"] = parse_imgvr_taxonomy(rec["imgvr_lineage"])
    if rec.get("genomad_class", "Unclassified") != "Unclassified":
        candidates["geNomAD"] = {rank: rec.get(f"genomad_{rank}", "Unclassified") for rank in RANKS}
    if rec.get("phabox_family", "Unclassified") != "Unclassified":
        candidates["PhaBOX2"] = {rank: rec.get(f"phabox_{rank}", "Unclassified") for rank in RANKS}
    reached = finest_rank(candidates.get(chosen, {}))
    depth = RANKS.index(reached) if reached else -1
    finer = [
        f"{source}:{finest_rank(taxonomy)}"
        for source, taxonomy in candidates.items()
        if source != chosen and finest_rank(taxonomy) and RANKS.index(finest_rank(taxonomy)) > depth
    ]
    return {"consensus_rank": reached, "consensus_finer_rank_sources": ";".join(finer)}
