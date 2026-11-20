"""Bind an existing set of matrices without rewriting or relabelling its values."""

import argparse
import os
import sys
import tempfile
from pathlib import Path

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / "workflow/scripts"))

from lib.atomic_json import atomic_json  # noqa: E402
from lib.content_hash import file_sha256  # noqa: E402
from lib.contracts import read_json, schema_registry, validate_product  # noqa: E402
from lib.fasta import read_fasta  # noqa: E402
from lib.states import COMPLETED, EMPTY_CANDIDATES, public_state, write_status  # noqa: E402


def publish(policy, catalog, source_status, files, manifest, status, source_product=None):
    schema = schema_registry(REPO / "schemas")["abundance_set@1"]
    if set(files) != set(schema["members"]):
        raise ValueError("An abundance product requires all four matrix roles together")
    current = manifest.parent.resolve()
    if any(path.resolve().parent != current for path in (*files.values(), source_status)):
        raise ValueError("Abundance matrices and status must belong to the same policy directory")
    original = read_json(source_status)
    hashes = {role: file_sha256(path) for role, path in files.items()}
    if source_product is None:
        native_policy = policy if policy == "breadth_filtered" else "coverm_" + policy
        if original.get("policy") != native_policy:
            raise ValueError("Selected policy disagrees with the original abundance status")
        samples = original["samples"]
    else:
        source = read_json(source_product)["metadata"]
        if original.get("default_policy") != policy or source["policy"] != policy:
            raise ValueError("Default copies and selected strategy disagree on policy")
        if hashes != source["file_sha256"]:
            raise ValueError("Default matrix bytes differ from the selected strategy's product")
        samples = source["sample_ids"]

    ids = [name for name, _ in read_fasta(catalog)]
    if len(set(ids)) != len(ids):
        raise ValueError("Representative catalog repeats an identifier")
    state = COMPLETED if ids else EMPTY_CANDIDATES
    if public_state(original["state"]) != state or (
        source_product is None
        and (
            type(original.get("reference_sequences")) is not int
            or original["reference_sequences"] != len(ids)
        )
    ):
        raise ValueError("The abundance status disagrees with the catalog")
    payload = {
        "metadata": {"policy": policy, "sample_ids": samples, "file_sha256": hashes},
        "files": {role: path.name for role, path in files.items()},
    }
    references = {"votu_catalog@1": {"representatives": [{"votu": name} for name in ids]}}
    descriptor, pathname = tempfile.mkstemp(prefix=".abundance-contract-", dir=current)
    os.close(descriptor)
    temporary = Path(pathname)
    try:
        atomic_json(temporary, payload)
        results = validate_product(temporary, schema, references=references)
        if {row["vOTU"] for row in results["counts"]} != set(ids):
            raise ValueError("Abundance matrices do not cover the selected catalog")
        temporary.replace(manifest)
    finally:
        temporary.unlink(missing_ok=True)
    write_status(status, state, origin="this_run", policy=policy, file_sha256=hashes)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--policy", required=True, choices=("breadth_filtered", "primary", "strict"))
    for name in ("catalog", "source-status", "counts", "tpm", "rpkm", "mean-depth", "manifest", "status"):
        parser.add_argument(f"--{name}", required=True, type=Path)
    parser.add_argument("--source-product", type=Path)
    args = vars(parser.parse_args())
    files = {role: args.pop(role) for role in ("counts", "tpm", "rpkm", "mean_depth")}
    publish(files=files, **args)


if __name__ == "__main__":
    main()
