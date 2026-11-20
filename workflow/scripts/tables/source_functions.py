"""Source-derived table parsing and taxonomy-priority functions."""

from functools import cache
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


_IPHOP_MEMBERS = {"parse_iphop_lineage", "read_iphop", "iphop_records", "iphop_score", "shared_lineage"}
_CRISPR_MEMBERS = {"CRISPROPENDB_STATUSES", "read_crispropendb"}


@cache
def _load_saved_owner(relative):
    path = Path(__file__).resolve().parents[3] / relative
    spec = importlib.util.spec_from_file_location(path.stem, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def __getattr__(name):
    if name in _IPHOP_MEMBERS:
        module = _load_saved_owner("modules/host_prediction/scripts/saved_iphop_table.py")
    elif name in _CRISPR_MEMBERS:
        module = _load_saved_owner("modules/crispr_host_prediction/scripts/saved_crispropendb_table.py")
    else:
        raise AttributeError(name)
    return getattr(module, name)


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
