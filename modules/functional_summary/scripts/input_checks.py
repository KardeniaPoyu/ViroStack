"""Verify files bound to saved typed functional summary inputs."""

import argparse
import json
import re
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / "workflow/scripts"))
from lib.atomic_json import atomic_json  # noqa: E402
from lib.content_hash import file_sha256  # noqa: E402
from lib.contracts import inside, read_bundle, read_json, read_product, schema_registry  # noqa: E402

GENES = "gene_annotations@1"
ABUNDANCE = "abundance_set@1"


def retained_reference(status, role):
    """Read a retained legacy artifact path and digest from an imported receipt."""
    status = Path(status)
    record = read_json(status)
    if not isinstance(record, dict):
        raise ValueError(f"{status}: expected a gene annotation status object")
    artifacts = record.get("retained_artifacts", {})
    if not isinstance(artifacts, dict):
        raise ValueError(f"{status}: retained_artifacts must map roles to path and sha256")
    if role not in artifacts:
        return None
    artifact = artifacts[role]
    if (
        not isinstance(artifact, dict)
        or set(artifact) != {"path", "sha256"}
        or not isinstance(artifact["path"], str)
        or not isinstance(artifact["sha256"], str)
        or re.fullmatch(r"[a-f0-9]{64}", artifact["sha256"]) is None
    ):
        raise ValueError(f"{status}: invalid retained artifact {role!r}")
    return inside(status.parent, artifact["path"]), artifact["sha256"]


def _verify_gene(binding, schemas):
    table = Path(binding["files"]["table"])
    status = Path(binding["files"]["status"])
    artifact = Path(binding["artifact"]).resolve()
    if len({table.resolve(), status.resolve(), artifact}) != 3:
        raise ValueError("The gene table, retained artifact and status must be distinct files")
    initial = file_sha256(status)
    record = read_json(status)
    read_product(status, schemas["status@1"])
    native = binding.get("origin") == "this_run"
    if native:
        if (
            record.get("state") not in {"completed", "no_hits", "empty_candidates"}
            or record.get("origin") != "this_run"
        ):
            raise ValueError(f"{status}: no usable native gene annotation receipt")
    elif record.get("state") != "completed":
        raise ValueError(f"{status}: only a completed gene annotation receipt can bind a retained artifact")
    expected = retained_reference(status, binding["role"])
    if expected is None or expected[0] != artifact or (not native and expected[1] != binding["sha256"]):
        raise ValueError(f"{status}: retained artifact selection changed after planning")
    artifact_digest = expected[1]
    table_digest = file_sha256(table)
    if table_digest != record.get("table_sha256"):
        raise ValueError(f"{status}: gene table digest differs from its status")
    read_product(table, schemas[GENES])
    if file_sha256(table) != table_digest or file_sha256(status) != initial:
        raise ValueError(f"{status}: gene inputs changed during validation")
    if file_sha256(artifact) != artifact_digest:
        raise ValueError(f"{status}: retained artifact digest differs for {binding['role']}")
    return {"table_sha256": table_digest, "status_sha256": initial, "artifact_sha256": artifact_digest}


def _verify_abundance(files, schema):
    manifest = Path(files["manifest"])
    digest = file_sha256(manifest)
    document = read_json(manifest)
    read_bundle(manifest, schema)
    if set(files) != {"manifest", *schema["members"]} or any(
        Path(files[role]).resolve() != inside(manifest.parent, document["files"][role])
        for role in schema["members"]
    ):
        raise ValueError(f"{manifest}: bound files differ from the complete abundance set")
    if file_sha256(manifest) != digest:
        raise ValueError(f"{manifest}: abundance manifest changed during validation")
    return digest


def verify_inputs(binding, marker):
    schemas = schema_registry(REPO / "schemas")
    gene, abundance = binding["gene"], binding["abundance"]
    paths = (list(gene["files"].values()) + [gene["artifact"]] if gene else []) + list(
        (abundance or {}).values()
    )
    if marker.resolve() in {Path(path).resolve() for path in paths}:
        raise ValueError("The validation marker must be separate from its inputs")
    receipt = {}
    if gene:
        receipt["gene_annotations"] = _verify_gene(gene, schemas)
    if abundance:
        receipt["abundance_set_sha256"] = _verify_abundance(abundance, schemas[ABUNDANCE])
    atomic_json(marker, receipt)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binding", type=json.loads, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    verify_inputs(args.binding, args.output)


if __name__ == "__main__":
    main()
