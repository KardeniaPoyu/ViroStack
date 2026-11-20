"""Publish identities already recorded by candidate merging, without reading sequence data."""

import argparse
import json
import re
import sys
import tempfile
from pathlib import Path

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / "workflow/scripts"))

from lib.content_hash import file_sha256  # noqa: E402
from lib.contracts import read_json, schema_registry, validate_product  # noqa: E402
from lib.states import COMPLETED, EMPTY_CANDIDATES, UNAVAILABLE, public_state, write_status  # noqa: E402
from lib.tables import read_tsv, write_tsv  # noqa: E402


def publish(samples, sources, statuses, table, status):
    if (
        not isinstance(samples, list)
        or not all(
            isinstance(name, str) and re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", name) for name in samples
        )
        or len(set(samples)) != len(samples)
    ):
        raise ValueError("Candidate ledger requires distinct valid sample identifiers")
    schema = schema_registry(REPO / "schemas")["sequence_identity@1"]
    hash_column = next(field for field in schema["columns"] if field["name"] == "sequence_sha256")
    sha256 = re.compile(hash_column["pattern"])
    identities, evidence = [], []
    for sample, source_path, status_path in zip(samples, sources, statuses, strict=True):
        _, rows = read_tsv(source_path, ["candidate_id"])
        original = read_json(status_path)
        source_state = public_state(original["state"])
        count = original.get("candidate_count")
        ids = {row["candidate_id"] for row in rows}
        count_verified = (
            type(count) is int
            and count == len(rows) == len(ids)
            and "" not in ids
            and source_state == (COMPLETED if rows else EMPTY_CANDIDATES)
        )
        unverified_sha = 0
        unbound_parent = 0
        for row in rows:
            sequence_hash = row.get("sequence_sha256", "")
            digest_verified = bool(sha256.fullmatch(sequence_hash))
            unverified_sha += not digest_verified
            unbound_parent += row.get("parent_id") not in (None, "", "NA")
            if count_verified and digest_verified:
                # Native IDs are retained in the input ledger. The added prefix scopes the
                # same observation to its sample. Placement alone is not an identity record
                # for the parent, so a parent foreign key is not asserted here.
                identities.append(
                    {
                        "sequence_id": f"{sample}:{row['candidate_id']}",
                        "parent_id": None,
                        "region_start": None,
                        "region_end": None,
                        "sequence_sha256": sequence_hash,
                    }
                )
        evidence.append(
            {
                "sample_id": sample,
                "source_ledger_sha256": file_sha256(source_path),
                "source_status_sha256": file_sha256(status_path),
                "source_rows": len(rows),
                "source_candidate_count": count,
                "count_verified": count_verified,
                "count_unverified_rows": 0 if count_verified else len(rows),
                "sha_unverified_rows": unverified_sha,
                "unbound_parent_rows": unbound_parent,
            }
        )
    state = COMPLETED if identities else EMPTY_CANDIDATES
    if any(not item["count_verified"] or item["sha_unverified_rows"] for item in evidence):
        state = UNAVAILABLE
    table.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".candidate-identity-", dir=table.parent) as temporary:
        scratch = Path(temporary) / "identity.tsv"
        write_tsv(scratch, identities, [field["name"] for field in schema["columns"]])
        validate_product(scratch, schema)
        scratch.replace(table)
    write_status(status, state, origin="this_run", identity_rows=len(identities), samples=evidence)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--samples", required=True, type=json.loads)
    parser.add_argument("--sources", required=True, nargs="+", type=Path)
    parser.add_argument("--statuses", required=True, nargs="+", type=Path)
    parser.add_argument("--table", required=True, type=Path)
    parser.add_argument("--status", required=True, type=Path)
    publish(**vars(parser.parse_args()))


if __name__ == "__main__":
    main()
