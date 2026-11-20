"""Publish taxonomy decisions from existing, bound classification feature products."""

import argparse
import json
import sys
from pathlib import Path

import yaml

from consensus import choose_consensus, consensus_family_evidence, consensus_rank_evidence
from policies import PHABOX_WITHOUT_GENOMAD_CLASS, TAXONOMY_POLICIES

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "workflow/scripts"))
from lib.content_hash import file_sha256  # noqa: E402
from lib.contracts import inside, read_json  # noqa: E402
from lib.fasta import read_fasta  # noqa: E402
from lib.feature_products import load_features  # noqa: E402
from lib.publish_products import publish_features  # noqa: E402
from lib.states import COMPLETED, EMPTY_CANDIDATES  # noqa: E402
from modules.viral_annotation.scripts.native_tables import imgvr_metadata  # noqa: E402


def catalog_file(manifest):
    bundle = read_json(manifest)
    catalog = inside(manifest.parent, bundle["files"]["sequence_file"])
    if file_sha256(catalog) != bundle["metadata"]["catalog_sha256"]:
        raise ValueError("Catalog sequence file does not match its declared SHA-256")
    return catalog


def consensus_columns(record, identity, coverage, policy):
    """Use the existing decision and provenance functions in the legacy order."""
    source, confidence, ranks = choose_consensus(
        record, identity, coverage, phabox_fallback=policy == PHABOX_WITHOUT_GENOMAD_CLASS
    )
    return {
        "consensus_source": source,
        "consensus_confidence": confidence,
        **{f"consensus_{rank}": value for rank, value in ranks.items()},
        **consensus_rank_evidence(record, source, identity, coverage),
        **consensus_family_evidence(record, source, ranks),
    }


def publish_taxonomy(args):
    catalog = args.catalog if args.catalog is not None else catalog_file(args.catalog_manifest)
    ids = {identifier for identifier, _ in read_fasta(catalog)}
    metadata = yaml.safe_load(args.manifest.read_text(encoding="utf-8"))
    fields = metadata["provides"]["taxonomy"]["fields"]
    values, columns, _ = load_features(args.features, catalog, ids)
    known_columns = {column["column"] for column in columns}
    if not args.bindings or set(args.bindings.values()) - known_columns:
        raise ValueError("Taxonomy bindings must name fields of the selected feature products")
    records = {
        votu: {alias: row[column] for alias, column in args.bindings.items() if column in row}
        for votu, row in values.items()
    }
    # Existing metadata provides a lineage for the reported target, not a new target choice.
    if args.imgvr_metadata is not None and "imgvr_uvig" in args.bindings:
        wanted = {row["imgvr_uvig"] for row in records.values() if row.get("imgvr_uvig")}
        lineages = imgvr_metadata(args.imgvr_metadata, wanted)
        for row in records.values():
            if "imgvr_uvig" in row:
                target = lineages.get(row["imgvr_uvig"], {})
                row["imgvr_lineage"] = target.get("Taxonomic classification", "")
    projected = {}
    for identifier in ids:
        result = consensus_columns(records.get(identifier, {}), args.identity, args.coverage, args.policy)
        projected[identifier] = {name: result[spec["compatibility_name"]] for name, spec in fields.items()}
    state = COMPLETED if ids else EMPTY_CANDIDATES
    publish_features(catalog, args.table, args.status, fields, projected, state)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    catalog = parser.add_mutually_exclusive_group(required=True)
    catalog.add_argument("--catalog", type=Path)
    catalog.add_argument("--catalog-manifest", type=Path)
    parser.add_argument("--features", required=True, type=json.loads)
    parser.add_argument("--bindings", required=True, type=json.loads)
    parser.add_argument("--policy", choices=TAXONOMY_POLICIES, required=True)
    parser.add_argument("--identity", type=float, required=True)
    parser.add_argument("--coverage", type=float, required=True)
    parser.add_argument("--imgvr-metadata", type=Path)
    for name in ("manifest", "table", "status"):
        parser.add_argument(f"--{name}", required=True, type=Path)
    args = parser.parse_args(argv)
    if not 0 < args.identity <= 100 or not 0 < args.coverage <= 100:
        parser.error("identity and coverage must be percentages greater than zero and at most 100")
    publish_taxonomy(args)


if __name__ == "__main__":
    main()
