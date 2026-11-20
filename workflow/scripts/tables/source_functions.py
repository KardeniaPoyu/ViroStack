"""Source-derived table parsing and taxonomy-priority functions."""

import csv
import importlib.util
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "catalogs"))
import membership  # noqa: E402

# Keep historical imports available while the implementation lives with the producer.
_native_path = Path(__file__).resolve().parents[3] / "modules/viral_annotation/scripts/native_tables.py"
_native_spec = importlib.util.spec_from_file_location("virostack_annotation_native_tables", _native_path)
_native = importlib.util.module_from_spec(_native_spec)
_native_spec.loader.exec_module(_native)

pair_ani = _native.pair_ani
ko_ids = _native.ko_ids
IMGVR_LEGACY_FIELDS = _native.IMGVR_LEGACY_FIELDS
IMGVR_REQUIRED = _native.IMGVR_REQUIRED
IMGVR_COLUMNS = _native.IMGVR_COLUMNS
IMGVR_QUERY_SIDE = _native.IMGVR_QUERY_SIDE
IMGVR_MIN_PIDENT = _native.IMGVR_MIN_PIDENT
RANKS = _native.RANKS
PREFIX_TO_RANK = _native.PREFIX_TO_RANK
parse_imgvr_taxonomy = _native.parse_imgvr_taxonomy
split_multi = _native.split_multi
read_dramv = _native.read_dramv
dramv_records = _native.dramv_records
protein_to_votu = _native.protein_to_votu
read_eggnog = _native.read_eggnog
parse_genomad_lineage = _native.parse_genomad_lineage
parse_phabox_lineage = _native.parse_phabox_lineage
read_genomad = _native.read_genomad
genomad_records = _native.genomad_records
read_phabox = _native.read_phabox
phabox_records = _native.phabox_records
imgvr_passes = _native.imgvr_passes
imgvr_rows = _native.imgvr_rows
column_counts = _native.column_counts
imgvr_pair = _native.imgvr_pair
overlap = _native.overlap
best_imgvr_hits = _native.best_imgvr_hits
imgvr_records = _native.imgvr_records
merged_span = _native.merged_span
imgvr_metadata = _native.imgvr_metadata


_taxonomy_path = Path(__file__).resolve().parents[3] / "modules/taxonomy_consensus/scripts/consensus.py"
_taxonomy_spec = importlib.util.spec_from_file_location("virostack_taxonomy_consensus", _taxonomy_path)
_taxonomy = importlib.util.module_from_spec(_taxonomy_spec)
_taxonomy_spec.loader.exec_module(_taxonomy)

names_taxon = _taxonomy.names_taxon
FAMILY_TAKEN = _taxonomy.FAMILY_TAKEN
phabox_family_check = _taxonomy.phabox_family_check
genomad_taxonomy = _taxonomy.genomad_taxonomy
choose_consensus = _taxonomy.choose_consensus
consensus_family_evidence = _taxonomy.consensus_family_evidence
finest_rank = _taxonomy.finest_rank
consensus_rank_evidence = _taxonomy.consensus_rank_evidence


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


# phabox_family_check: whether PhaBOX's family fills in a geNomad call without a family (B4-D10).
