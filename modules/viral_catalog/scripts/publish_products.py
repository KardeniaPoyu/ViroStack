"""Describe an already completed catalog without changing its files."""

import argparse
import sys
import tempfile
from pathlib import Path

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / "workflow/scripts"))

from catalogs.membership import check, read_clusters, read_manifest  # noqa: E402
from lib.atomic_json import atomic_json  # noqa: E402
from lib.content_hash import file_sha256  # noqa: E402
from lib.contracts import foreign_keys, read_json, read_table, schema_registry, validate_product  # noqa: E402
from lib.fasta import read_fasta  # noqa: E402
from lib.states import COMPLETED, EMPTY_CANDIDATES, public_state, write_status  # noqa: E402
from lib.tables import read_tsv, write_tsv  # noqa: E402


def publish(sequence_file, members, clusters, membership, status, output):
    output = output.resolve()
    sequence_file = sequence_file.resolve()
    sequence_path = sequence_file.relative_to(output).as_posix()
    source = read_manifest(members)
    partition = read_clusters(clusters, native=True)
    check(partition, source, clusters, members)
    assigned = [(rep, member) for rep, group in partition for member in group]
    _, membership_rows = read_tsv(membership, ["representative_id", "member_id"])
    recorded_edges = [(row["representative_id"], row["member_id"]) for row in membership_rows]
    if recorded_edges != assigned or {member for _, member in assigned} != set(source):
        raise ValueError("Existing membership, cluster and member records disagree")
    if [identifier for identifier, _ in read_fasta(sequence_file)] != [rep for rep, _ in partition]:
        raise ValueError("Representative sequence identifiers disagree with the cluster record")
    original = read_json(status)
    state = COMPLETED if partition else EMPTY_CANDIDATES
    if (
        public_state(original["state"]) != state
        or type(original.get("candidate_count")) is not int
        or original.get("candidate_count") != len(source)
        or type(original.get("representative_count")) is not int
        or original.get("representative_count") != len(partition)
    ):
        raise ValueError("Existing catalog counts or state disagree with recorded membership")

    schemas = schema_registry(REPO / "schemas")
    identity_schema = schemas["sequence_identity@1"]
    bundle_schema = schemas["votu_catalog@1"]
    rows = {
        "representatives": [{"votu": rep, "sequence_id": rep} for rep, _ in partition],
        "members": [
            {
                "votu": rep,
                "sequence_id": member,
                "sample_id": source[member].get("sample_id", source[member].get("sample")) or None,
            }
            for rep, member in assigned
        ],
        "clusters": [{"votu": rep, "member_count": len(group)} for rep, group in partition],
    }
    identities = [
        {
            "sequence_id": member,
            "parent_id": None,
            "region_start": None,
            "region_end": None,
            "sequence_sha256": record["sequence_sha256"],
        }
        for member, record in source.items()
    ]
    destinations = output / "products"
    destinations.mkdir(parents=True, exist_ok=True)
    manifest = output / "catalog.product.json"
    references = {}
    with tempfile.TemporaryDirectory(prefix=".catalog-contract-", dir=destinations) as temporary:
        scratch = Path(temporary)
        identity = scratch / "sequence_identity.tsv"
        write_tsv(identity, identities, [field["name"] for field in identity_schema["columns"]])
        references["sequence_identity@1"] = validate_product(identity, identity_schema)
        tables = {}
        for role, records in rows.items():
            schema = bundle_schema["members"][role]
            path = scratch / f"{role}.tsv"
            write_tsv(path, records, [field["name"] for field in schema["columns"]])
            tables[role] = read_table(path, schema)
        foreign_keys(tables, bundle_schema, references, manifest)
        for path in scratch.iterdir():
            path.replace(destinations / path.name)
    atomic_json(
        manifest,
        {
            "metadata": {"catalog_sha256": file_sha256(sequence_file)},
            "files": {**{role: f"products/{role}.tsv" for role in rows}, "sequence_file": sequence_path},
        },
    )
    write_status(
        destinations / "catalog_status.json",
        state,
        origin="this_run",
        candidate_count=len(source),
        representative_count=len(partition),
        member_ledger_sha256=file_sha256(members),
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("sequence-file", "members", "clusters", "membership", "status", "output"):
        parser.add_argument(f"--{name}", required=True, type=Path)
    args = parser.parse_args()
    publish(**vars(args))


if __name__ == "__main__":
    main()
