"""Read saved member and cluster tables for the compatibility projection."""

from pathlib import Path

from catalogs import membership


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


def clusters(read):
    manifest = read_manifest(Path(read.inputs["members"]))
    rows = read_clusters(Path(read.inputs["clusters"]), manifest)
    if rows.keys() != read.expected:
        raise ValueError("Cluster representatives and catalog IDs differ")
    read.views["membership"] = rows
