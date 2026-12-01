"""Source-derived table parsing and taxonomy-priority functions."""

import csv
import sys
from pathlib import Path

# The vOTU catalog's column expansion (audit V03) also measures IMG/VR identity (decision B4-D15).
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "catalogs"))
import membership  # noqa: E402
import pair_ani  # noqa: E402

# KO cells are read like the KEGG branch reads them (audit V45).
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from lib.cells import ko_ids  # noqa: E402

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
    with path.open(newline="") as fh:
        return dramv_records(csv.DictReader(fh, delimiter="\t"))


def dramv_records(rows):
    """Aggregate selected DRAM-v gene rows on the representative sequence axis."""
    agg = {}
    for row in rows:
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

        # One gene can carry several KOs (`K00001,K00002`); each counts once per vOTU (audit V45).
        rec["dramv_ko_ids"].update(ko_ids(row.get("ko_id", "")))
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
    with path.open(newline="") as fh:
        return iphop_records(csv.DictReader(fh, delimiter="\t"))


def iphop_records(rows):
    """Normalize verified genus rows with the original confidence ranking and tie order."""
    candidates = {}
    for row in rows:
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


# geNomad keeps empty ranks in place (Caudoviricetes;;Zobellviridae: no order, a family), and a lineage may
# stop early (Viruses;Duplodnaviria), so the parser reads by position. A lineage that dropped a middle rank
# would put a name under the wrong rank. ICTV rank endings catch that: a name ending in -viridae (family),
# -virales (order), -viricetes (class), -viricota (phylum), -virae (kingdom) or -viria (realm) belongs only
# to its own rank. None of the 9,467 lineages of one real run broke this.
RANK_ENDINGS = {
    "realm": "viria",
    "kingdom": "virae",
    "phylum": "viricota",
    "class": "viricetes",
    "order": "virales",
    "family": "viridae",
}


def parse_genomad_lineage(lineage):
    # geNomAD lineage: Viruses;Duplodnaviria;Heunggongvirae;Uroviricota;Caudoviricetes;;
    vals = [x.strip() for x in (lineage or "").split(";")]
    vals = vals[1:] if vals and vals[0] == "Viruses" else vals
    if len(vals) > len(RANKS):
        raise ValueError(f"geNomad lineage has more ranks than {len(RANKS)}: {lineage!r}")
    for rank, value in zip(RANKS, vals):
        for other, ending in RANK_ENDINGS.items():
            if value and other != rank and value.endswith(ending):
                raise ValueError(
                    f"geNomad lineage puts {value!r} at rank {rank}, but its ending marks a {other}; "
                    f"a rank may have been left out: {lineage!r}"
                )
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
    """members.tsv rows by joint_id; a sequence with two rows is refused (CFG021, audit V54)."""
    return membership.read_manifest(path)


def read_clusters(path: Path, manifest):
    """Member count and source samples per vOTU, after the catalog's membership rules (audit V54).

    A member listed twice or without a manifest row is an error (CFG021), never a count. A member whose
    row names no sample (``inputs.viral_candidates``, audit V50) counts as a member, not as a sample.
    """
    listed = membership.read_clusters(path)
    membership.check(listed, manifest, path, "the member manifest")
    clusters = {}
    for representative, members in listed:
        samples = {manifest[m].get("sample") or manifest[m].get("sample_id", "") for m in members} - {""}
        clusters[representative] = {
            "cluster_member_count": len(members),
            "cluster_source_sample_count": len(samples),
            "cluster_source_samples": ";".join(sorted(samples)),
        }
    return clusters


def read_genomad(path: Path):
    with path.open(newline="") as handle:
        return genomad_records(csv.DictReader(handle, delimiter="\t"))


def genomad_records(rows):
    out = {}
    for row in rows:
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
    with path.open(newline="") as handle:
        return phabox_records(csv.DictReader(handle, delimiter="\t"))


def phabox_records(rows):
    out = {}
    for row in rows:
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


# The IMG/VR BLAST table of `viral_annotation` (workflow/scripts/annotation/run_tool.py). Since decision
# B4-D15 its first line names the columns and it ends with `btop`; a table written before has no header
# line and these 14 columns in this order (`qseqid` ... `slen`).
IMGVR_LEGACY_FIELDS = (
    "qseqid",
    "sseqid",
    "pident",
    "length",
    "mismatch",
    "gapopen",
    "qstart",
    "qend",
    "sstart",
    "send",
    "evalue",
    "bitscore",
    "qlen",
    "slen",
)
IMGVR_REQUIRED = (
    "pident",
    "length",
    "qstart",
    "qend",
    "sstart",
    "send",
    "evalue",
    "bitscore",
    "qlen",
    "slen",
)
# imgvr_identity_method: identity and coverage from btop alignment columns, or the query-side rule (no btop).
IMGVR_COLUMNS, IMGVR_QUERY_SIDE = "unique_columns", "query_side_bases"
IMGVR_MIN_PIDENT = 70.0


def imgvr_rows(path: Path, *, strict=False, allow_empty_marker=False):
    """(rows as dicts, whether the table has ``btop``) of an IMG/VR BLAST table.

    A table whose first line names its columns (``pident`` and ``qseqid`` or ``qaccver`` among them)
    is read by column name and every row must have every column. A table without that line is one
    written before decision B4-D15: its first 14 columns are read by position and shorter lines are
    skipped, as before. Rows keep their line number under ``_line``.
    The named adapter requests strict legacy row widths. Its empty-candidate
    state also allows the producer's header-only status placeholder.
    """
    rows, header = [], None
    with Path(path).open() as handle:
        for number, line in enumerate(handle, start=1):
            fields = line.rstrip("\n").split("\t")
            if strict and fields == [""]:
                continue
            if allow_empty_marker and number == 1 and fields == ["status"]:
                if any(part.strip() for part in handle):
                    raise ValueError(f"IMG/VR table {path}: empty-candidate marker has data rows")
                return [], False
            if number == 1 and "pident" in fields and set(pair_ani.QUERY_ID) & set(fields):
                header = fields
                query = next(name for name in pair_ani.QUERY_ID if name in fields)
                target = next((name for name in pair_ani.TARGET_ID if name in fields), None)
                missing = [name for name in IMGVR_REQUIRED if name not in fields]
                if len(set(fields)) != len(fields) or target is None or missing:
                    raise ValueError(
                        f"IMG/VR table {path}: header lacks or repeats BLAST columns "
                        f"({', '.join(missing + ([] if target else ['sseqid']))}): {' '.join(fields)}"
                    )
                continue
            if header is None:
                if strict and len(fields) != len(IMGVR_LEGACY_FIELDS):
                    raise ValueError(
                        f"IMG/VR table {path} line {number}: expected {len(IMGVR_LEGACY_FIELDS)} "
                        f"legacy BLAST columns, found {len(fields)}"
                    )
                if len(fields) < len(IMGVR_LEGACY_FIELDS):
                    continue
                row = dict(zip(IMGVR_LEGACY_FIELDS, fields))
            else:
                if fields == [""]:
                    continue
                if len(fields) != len(header):
                    raise ValueError(
                        f"IMG/VR table {path} line {number}: {len(fields)} columns, the header names {len(header)}"
                    )
                row = dict(zip(header, fields))
                row["qseqid"], row["sseqid"] = row[query], row[target]
            row["_line"] = number
            rows.append(row)
    return rows, header is not None and "btop" in header


def column_counts(rows, qlen, slen):
    """Counted alignment columns of one vOTU/subject pair (the V03 counting), as ``pair_ani.accept``.

    The HSPs are expanded from ``btop`` and taken in the order of ``pair_ani.default_key`` (bitscore
    descending, then length descending, qstart, sstart, qend, send); a column counts only when neither
    its query nor its target base was counted before. Returns ``accepted`` and ``identical`` columns
    (gap columns counted, BLAST's pident convention) and the distinct ``query_positions`` and
    ``target_positions`` of those columns: identity and coverage come from the same columns (audit V42).
    """
    hsps = [row.get("_hsp") or pair_ani.Hsp(row, row["_line"]) for row in rows]
    for h in hsps:
        if h.qstart < 1 or h.qend > qlen or min(h.sstart, h.send) < 1 or max(h.sstart, h.send) > slen:
            raise ValueError(f"line {rows[0]['_line']}: HSP coordinates outside qlen {qlen} or slen {slen}")
    ordered = sorted(hsps, key=pair_ani.default_key)
    moving = pair_ani.overlapping([h.query_interval() for h in ordered]) | pair_ani.overlapping(
        [h.target_interval() for h in ordered]
    )
    return pair_ani.accept(ordered, qlen, slen) if moving else pair_ani.summed(ordered)


def imgvr_pair(rows, columns=False):
    """Identity and coverage of one vOTU/subject pair over all of its HSPs.

    With ``columns`` (the table has ``btop``, decision B4-D15) each query base and each target base is
    counted once (``column_counts``): ``pident`` is identical / counted columns and ``qcov``/``scov``
    the query/target bases of those same columns over qlen/slen, so a second query region aligned to
    subject bases already counted adds neither identity nor coverage (audit V42). Without it (a stored
    search written before) each query base is used once: HSPs in a fixed order (bitscore descending,
    then length descending, then qstart, sstart), each adds only the query positions no earlier HSP
    covered, its identity applied evenly over them; two query regions aligned to one subject region
    both count (audit V13), and ``qcov``/``scov`` are the merged spans of the pair's HSPs.
    ``qcov_union``/``scov_union`` are those merged spans in both cases; no threshold reads them.
    """
    qlen, slen = float(rows[0]["qlen"]), float(rows[0]["slen"])
    union = {
        "qcov_union": merged_span([(row["qstart"], row["qend"]) for row in rows]) / qlen if qlen else 0.0,
        "scov_union": merged_span([(row["sstart"], row["send"]) for row in rows]) / slen if slen else 0.0,
        "top": max(float(row["bitscore"]) for row in rows),
    }
    if columns:
        if len({(row["qlen"], row["slen"]) for row in rows}) != 1:
            raise ValueError(f"line {rows[0]['_line']}: rows of one pair have different qlen or slen")
        counts = column_counts(rows, int(rows[0]["qlen"]), int(rows[0]["slen"]))
        accepted = counts["accepted"]
        return {
            "pident": 100.0 * counts["identical"] / accepted if accepted else 0.0,
            "qcov": counts["query_positions"] / qlen if qlen else 0.0,
            "scov": counts["target_positions"] / slen if slen else 0.0,
            **union,
        }
    ordered = sorted(
        rows,
        key=lambda row: (
            -float(row["bitscore"]),
            -float(row["length"]),
            min(int(row["qstart"]), int(row["qend"])),
            int(row["sstart"]),
        ),
    )
    used, weighted, weight = [], 0.0, 0
    for row in ordered:
        left, right = sorted((int(row["qstart"]), int(row["qend"])))
        new = (right - left + 1) - overlap(used, left, right)
        used.append((left, right))
        weighted += float(row["pident"]) * new
        weight += new
    pident = weighted / weight if weight else 0.0
    return {"pident": pident, "qcov": union["qcov_union"], "scov": union["scov_union"], **union}


def overlap(intervals, left, right):
    """Positions of [left, right] already inside the union of ``intervals``."""
    clipped = [(max(a, left), min(b, right)) for a, b in intervals if a <= right and b >= left]
    return merged_span(clipped) if clipped else 0


def best_imgvr_hits(
    path: Path, min_pident=IMGVR_MIN_PIDENT, identity_percent=95.0, query_coverage_percent=85.0
):
    """Each vOTU's designated best IMG/VR subject, and whether any subject meets the thresholds.

    The designated best subject is the one with the highest-scoring single HSP (ties: identity, then
    length, then order); its columns (``imgvr_uvig`` ... ``imgvr_bitscore``) are what the taxonomy
    priority reads. BLAST often splits one alignment into several HSPs, so identity and coverage are
    taken over all of the pair's HSPs (``imgvr_pair``). Every subject is measured the same way:
    ``imgvr_best_target_qualifies`` says whether the designated subject meets ``identity_percent`` and
    ``query_coverage_percent``, ``imgvr_any_target_qualifies`` whether any subject does
    (``imgvr_qualifying_target_count`` of them; ``imgvr_qualifying_uvig`` the one with the highest
    single HSP). Before 2026-11-17 the best HSP's length was the coverage; before 2026-11-19
    overlapping HSPs counted their shared query bases twice in the identity (audit V13). A table with
    ``btop`` (decision B4-D15) counts each query and each target base once, for the identity and,
    since audit V42, for ``imgvr_qcov``/``imgvr_scov`` too; without ``btop`` the coverage is the merged
    span of the HSPs. ``imgvr_identity_method`` says which rule measured the row, and
    ``imgvr_qcov_hsp_union``/``imgvr_scov_hsp_union`` give the merged span either way (no threshold
    reads them).
    """
    table, columns = imgvr_rows(path)
    return imgvr_records(path, table, columns, min_pident, identity_percent, query_coverage_percent)


def imgvr_records(
    path, table, columns, min_pident=IMGVR_MIN_PIDENT, identity_percent=95.0, query_coverage_percent=85.0
):
    """Apply the same target ranking to legacy and already-verified alignment rows."""
    method = IMGVR_COLUMNS if columns else IMGVR_QUERY_SIDE
    hsps = {}
    for row in table:
        if float(row["pident"]) < min_pident:
            continue
        hsps.setdefault(row["qseqid"], []).append(row)
    best = {}
    for votu, rows in hsps.items():
        top = max(
            enumerate(rows),
            key=lambda item: (
                float(item[1]["bitscore"]),
                float(item[1]["pident"]),
                float(item[1]["length"]),
                -item[0],
            ),
        )[1]
        subject = top["sseqid"]
        by_subject = {}
        for row in rows:
            by_subject.setdefault(row["sseqid"], []).append(row)
        try:
            pairs = {name: imgvr_pair(same, columns) for name, same in by_subject.items()}
        except ValueError as error:
            raise ValueError(f"IMG/VR table {path}: {error}") from None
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
            "imgvr_evalue": top["evalue"],
            "imgvr_bitscore": float(top["bitscore"]),
            "imgvr_best_target_qualifies": "true" if subject in passing else "false",
            "imgvr_any_target_qualifies": "true" if passing else "false",
            "imgvr_qualifying_target_count": len(passing),
            "imgvr_qualifying_uvig": first.split("|", 1)[0],
            "imgvr_identity_method": method,
            "imgvr_qcov_hsp_union": chosen["qcov_union"],
            "imgvr_scov_hsp_union": chosen["scov_union"],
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


def names_taxon(value):
    """A rank value that names a taxon: not empty, ``Unclassified`` or a ``X_Unclassified`` filler."""
    value = (value or "").strip()
    return bool(value) and value != "Unclassified" and not value.endswith("_Unclassified")


# phabox_family_check: whether PhaBOX's family fills in a geNomad call without a family (B4-D10).
FAMILY_TAKEN = "taken"


def phabox_family_check(rec):
    """Whether PhaBOX's family may fill in geNomad's missing family (decision B4-D10).

    "" when the question does not arise: geNomad names a family, or PhaBOX names none. Otherwise
    ``taken`` when PhaBOX's own lineage names geNomad's class and, where both name an order, the same
    order; ``class_conflict`` when PhaBOX names another class; ``phabox_no_class`` when PhaBOX's
    lineage names no class and ``genomad_no_class`` when geNomad's names none (no class to check
    the two against, so the family is not taken); ``order_conflict`` when the classes agree and the
    orders differ (not taken: the decision does not settle it). Names are compared as written.
    """
    if names_taxon(rec.get("genomad_family")) or not names_taxon(rec.get("phabox_family")):
        return ""
    if not names_taxon(rec.get("genomad_class")):
        return "genomad_no_class"
    if not names_taxon(rec.get("phabox_class")):
        return "phabox_no_class"
    if rec["phabox_class"].strip() != rec["genomad_class"].strip():
        return "class_conflict"
    orders = [rec.get(f"{tool}_order") for tool in ("genomad", "phabox")]
    if all(names_taxon(order) for order in orders) and orders[0].strip() != orders[1].strip():
        return "order_conflict"
    return FAMILY_TAKEN


def genomad_taxonomy(rec):
    """geNomad's taxonomy, its missing family filled in from PhaBOX when ``phabox_family_check`` allows.

    Only the family is taken (its genus becomes ``FAMILY_Unclassified`` when geNomad names none);
    every other rank, PhaBOX's order and genus included, stays geNomad's.
    """
    taxonomy = {rank: rec.get(f"genomad_{rank}", "Unclassified") for rank in RANKS}
    if phabox_family_check(rec) == FAMILY_TAKEN:
        family = rec["phabox_family"].strip()
        taxonomy["family"] = family
        if not names_taxon(taxonomy["genus"]):
            taxonomy["genus"] = f"{family}_Unclassified"
    return taxonomy


def choose_consensus(rec, identity_percent=95.0, query_coverage_percent=85.0, *, phabox_fallback=False):
    """One taxonomy per vOTU: IMG/VR above both thresholds, else geNomad, else PhaBOX2.

    The order is a priority, not a comparison of depth: geNomad wins whenever it names a class (audit
    V13, values unchanged). Since decision B4-D10 a geNomad call without a family takes PhaBOX's family
    when PhaBOX's lineage names the same class (``genomad_taxonomy``); ``consensus_family_evidence``
    names the family's source. Before, geNomad's ``CLASS_Unclassified`` family stood.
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
    if (
        phabox_fallback
        and not names_taxon(rec.get("genomad_class"))
        and names_taxon(rec.get("phabox_family"))
    ):
        return "PhaBOX2", "medium", {rank: rec.get(f"phabox_{rank}", "Unclassified") for rank in RANKS}
    if rec.get("genomad_class", "Unclassified") != "Unclassified":
        return "geNomAD", "medium", genomad_taxonomy(rec)
    if rec.get("phabox_family", "Unclassified") != "Unclassified":
        return "PhaBOX2", "medium", {rank: rec.get(f"phabox_{rank}", "Unclassified") for rank in RANKS}
    return "unclassified", "low", {rank: "Unclassified" for rank in RANKS}


def consensus_family_evidence(rec, chosen, taxonomy):
    """``consensus_family_source`` and ``phabox_family_check`` of a chosen taxonomy (decision B4-D10).

    The source is the tool whose family the consensus names (``IMGVR_strict``, ``geNomAD``,
    ``PhaBOX2``), ``PhaBOX2`` also when it filled in a geNomad call, or ``none`` when the consensus
    names no family. The check is reported for geNomad calls only.
    """
    check = phabox_family_check(rec) if chosen == "geNomAD" else ""
    if not names_taxon(taxonomy.get("family")):
        source = "none"
    elif check == FAMILY_TAKEN:
        source = "PhaBOX2"
    else:
        source = chosen
    return {"consensus_family_source": source, "phabox_family_check": check}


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
    geNomad with a class, PhaBOX with a family; each is listed by its own taxonomy. The rank reached by
    a geNomad choice counts a family filled in from PhaBOX (``genomad_taxonomy``, decision B4-D10).
    Example: geNomad ``Caudoviricetes`` with an unclassified family and a PhaBOX family of another
    class; ``consensus_rank`` is then ``class`` and ``consensus_finer_rank_sources`` ``PhaBOX2:family``.
    Nothing here changes the chosen taxonomy.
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
    reached = finest_rank(genomad_taxonomy(rec) if chosen == "geNomAD" else candidates.get(chosen, {}))
    depth = RANKS.index(reached) if reached else -1
    finer = [
        f"{source}:{finest_rank(taxonomy)}"
        for source, taxonomy in candidates.items()
        if source != chosen and finest_rank(taxonomy) and RANKS.index(finest_rank(taxonomy)) > depth
    ]
    return {"consensus_rank": reached, "consensus_finer_rank_sources": ";".join(finer)}
