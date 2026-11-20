"""Project recorded catalog membership into fields retained by the summary view."""

from __future__ import annotations

import argparse
import sys
from collections import defaultdict
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parents[3]
MODULE = Path(__file__).resolve().parents[1] / "module.yaml"
sys.path.insert(0, str(ROOT / "workflow/scripts"))
from catalogs.membership import read_manifest  # noqa: E402
from lib.content_hash import file_sha256  # noqa: E402
from lib.contracts import read_json, read_product, schema_registry  # noqa: E402
from lib.fasta import sequence_lengths  # noqa: E402
from lib.feature_products import declared_products  # noqa: E402
from lib.publish_products import publish_features  # noqa: E402
from lib.states import COMPLETED, EMPTY_CANDIDATES, public_state  # noqa: E402


def _native_samples(members: list[dict], ledger: Path, source_status: Path, state: str) -> dict[str, str]:
    receipt = read_json(source_status)
    if not isinstance(receipt, dict) or public_state(receipt.get("state")) != state:
        raise ValueError("Catalog membership and its producer status disagree")
    digest = receipt.get("member_ledger_sha256")
    if file_sha256(ledger) != digest:
        raise ValueError("Native member ledger digest differs from the catalog status")
    raw = read_manifest(ledger)
    if file_sha256(ledger) != digest:
        raise ValueError("Native member ledger changed during the projection")
    if set(raw) != {row["sequence_id"] for row in members}:
        raise ValueError("Typed members and the native member ledger disagree")
    result = {}
    for member in members:
        identifier = member["sequence_id"]
        record = raw[identifier]
        reported = record.get("sample_id", record.get("sample"))
        if member["sample_id"] != (reported if reported not in (None, "", "NA") else None):
            raise ValueError(f"Typed and native sample for catalog member {identifier!r} disagree")
        # A literal NA is a valid native sample ID. The older typed table used
        # the same token for missing, so the digest-bound ledger disambiguates it.
        result[identifier] = record.get("sample") or record.get("sample_id", "")
    return result


def project(
    manifest: Path,
    table: Path,
    status: Path,
    *,
    member_ledger: Path | None = None,
    source_status: Path | None = None,
) -> None:
    """Publish length, member count and distinct source samples from saved records."""
    if (member_ledger is None) != (source_status is None):
        raise ValueError("Bind the native member ledger and its catalog status together")
    schema = schema_registry(ROOT / "schemas")["votu_catalog@1"]
    records, bound = read_product(manifest, schema)
    catalog = bound[1 + list(schema["members"]).index("sequence_file")]
    inputs = {path.resolve() for path in (*bound, MODULE, member_ledger, source_status) if path is not None}
    if any(path.is_dir() or path.resolve() in inputs for path in (table, status)):
        raise ValueError("Membership feature outputs must be files separate from the catalog inputs")
    lengths = sequence_lengths(catalog)
    if not all(lengths.values()) or set(lengths) != {row["votu"] for row in records["representatives"]}:
        raise ValueError("Representative sequence lengths or identifiers disagree with the catalog")
    state = COMPLETED if lengths else EMPTY_CANDIDATES
    samples_by_member = (
        _native_samples(records["members"], member_ledger, source_status, state)
        if member_ledger is not None and source_status is not None
        else {row["sequence_id"]: row["sample_id"] for row in records["members"]}
    )
    members = defaultdict(list)
    for row in records["members"]:
        members[row["votu"]].append(samples_by_member[row["sequence_id"]])
    projected = {}
    for row in records["clusters"]:
        votu, declared = row["votu"], row["member_count"]
        if votu not in lengths or len(members[votu]) != declared:
            raise ValueError(f"Recorded membership count does not match {votu}")
        samples = sorted({sample for sample in members[votu] if sample})
        projected[votu] = {
            "length": lengths[votu],
            "cluster_member_count": declared,
            "cluster_source_sample_count": len(samples),
            "cluster_source_samples": ";".join(samples),
        }
    if set(projected) != set(lengths) or set(members) - set(lengths):
        raise ValueError("Membership and catalog representatives disagree")
    fields = declared_products(yaml.safe_load(MODULE.read_text(encoding="utf-8")))["membership"]["fields"]
    publish_features(catalog, table, status, fields, projected, state, source_state=state)


def main(argv=None) -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("manifest", "table", "status"):
        parser.add_argument(f"--{key}", type=Path, required=True)
    parser.add_argument("--member-ledger", type=Path)
    parser.add_argument("--source-status", type=Path)
    args = parser.parse_args(argv)
    project(**vars(args))


if __name__ == "__main__":
    main()
