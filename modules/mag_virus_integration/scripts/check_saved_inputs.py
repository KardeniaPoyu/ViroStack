"""Verify retained MAG report files without recalculating any scientific evidence."""

import argparse
import json
import re
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / "workflow/scripts"))
from integration.integration_io import read, unique  # noqa: E402
from lib.atomic_json import atomic_json  # noqa: E402
from lib.content_hash import file_sha256  # noqa: E402
from lib.contracts import inside, read_bundle, read_json, read_product, schema_registry  # noqa: E402
from lib.states import COMPLETED, EMPTY_CANDIDATES, FILTERED_ALL, NO_HITS  # noqa: E402

OBSERVED_STATES = {COMPLETED, EMPTY_CANDIDATES, FILTERED_ALL, NO_HITS}


def retained_artifacts(status, roles):
    """Return confined historical files in the order recorded in their receipt."""
    status = Path(status)
    document = read_json(status)
    artifacts = document.get("retained_artifacts", {}) if isinstance(document, dict) else None
    if not isinstance(artifacts, dict):
        raise ValueError(f"{status}: retained_artifacts must map roles to path and sha256")
    result = {}
    for role in sorted(set(artifacts) & set(roles)):
        entries = artifacts[role] if role == "mag_abundance" else [artifacts[role]]
        if not isinstance(entries, list) or not entries:
            raise ValueError(f"{status}: expected at least one retained {role} file")
        result[role] = []
        for item in entries:
            if (
                not isinstance(item, dict)
                or set(item) != {"path", "sha256"}
                or not isinstance(item["path"], str)
                or not isinstance(item["sha256"], str)
                or re.fullmatch(r"[a-f0-9]{64}", item["sha256"]) is None
            ):
                raise ValueError(f"{status}: invalid retained {role} file")
            result[role].append({"path": str(inside(status.parent, item["path"])), "sha256": item["sha256"]})
    return result


def bound_paths(plan):
    files = list((plan["abundance"] or {}).values())
    if native := plan.get("native_mag_abundance"):
        files.extend([native["record"], *native["files"]])
    for item in plan["products"]:
        files.append(item["status"])
        if item["table"]:
            files.append(item["table"])
        files.extend(entry["path"] for group in item["artifacts"].values() for entry in group)
    return list(dict.fromkeys(files))


def _verify_bundle(files, schema):
    manifest = Path(files["manifest"])
    digest = file_sha256(manifest)
    document = read_json(manifest)
    read_bundle(manifest, schema)
    if set(files) != {"manifest", *schema["members"]} or any(
        Path(files[role]).resolve() != inside(manifest.parent, document["files"][role])
        for role in schema["members"]
    ):
        raise ValueError(f"{manifest}: selected files differ from the complete abundance set")
    if file_sha256(manifest) != digest:
        raise ValueError(f"{manifest}: abundance manifest changed during verification")
    return digest


def _verify_product(item, schemas, abundance_digest):
    status = Path(item["status"])
    digest = file_sha256(status)
    record = read_json(status)
    read_product(status, schemas["status@1"])
    if record["state"] not in OBSERVED_STATES:
        raise ValueError(f"{status}: saved report binding needs an observed result")
    if item["kind"] == "status@1" and "mag_abundance" in item["artifacts"] and record["state"] != COMPLETED:
        raise ValueError(f"{status}: a sample abundance receipt must be completed")
    if retained_artifacts(status, item["artifacts"]) != item["artifacts"]:
        raise ValueError(f"{status}: retained report files changed after planning")
    table = Path(item["table"]) if item["table"] else None
    rows, table_digest = None, None
    if table:
        table_digest = file_sha256(table)
        if table_digest != record.get("table_sha256"):
            raise ValueError(f"{status}: saved product table digest differs")
        columns = record.get("columns") if item["kind"] == "mag_features@1" else None
        data, _ = read_product(table, schemas[item["kind"]], columns=columns)
        rows = data[""]
        if file_sha256(table) != table_digest:
            raise ValueError(f"{table}: changed during verification")
    elif item["artifacts"].keys() != {"mag_abundance"} and (
        abundance_digest is None or record.get("bundle_sha256") != abundance_digest
    ):
        raise ValueError(f"{status}: the retained abundance table has a different bundle digest")
    targets = {status.resolve(), *([table.resolve()] if table else [])}
    for role, entries in item["artifacts"].items():
        for entry in entries:
            path = Path(entry["path"])
            if path in targets or file_sha256(path) != entry["sha256"]:
                raise ValueError(f"{status}: repeated file or digest differs for {role}")
            targets.add(path)
    if file_sha256(status) != digest:
        raise ValueError(f"{status}: changed during verification")
    return rows, {"status_sha256": digest, "table_sha256": table_digest, "files": item["artifacts"]}


def _verify_native_abundance(binding, schema):
    status = Path(binding["record"])
    digest = file_sha256(status)
    read_product(status, schema)
    record = read_json(status)
    if record["state"] != COMPLETED or record["origin"] != "this_run":
        raise ValueError(f"{status}: expected a completed native abundance receipt")
    files = retained_artifacts(status, ("mag_abundance",))
    entries = files.get("mag_abundance", ())
    if [entry["path"] for entry in entries] != [str(Path(path).resolve()) for path in binding["files"]]:
        raise ValueError(f"{status}: receipt differs from the planned MAG abundance files")
    for entry in entries:
        if file_sha256(entry["path"]) != entry["sha256"]:
            raise ValueError(f"{status}: retained input digest differs for {entry['path']}")
    if file_sha256(status) != digest:
        raise ValueError(f"{status}: changed during verification")
    return {"kind": "status@1", "status_sha256": digest, "table_sha256": None, "files": files}


def verify_saved_inputs(plan, output):
    paths = {Path(path).resolve() for path in bound_paths(plan)}
    if output.resolve() in paths:
        raise ValueError("Report verification output must be outside the selected files")
    schemas = schema_registry(REPO / "schemas")
    bundle = plan["abundance"]
    abundance_digest = _verify_bundle(bundle, schemas["abundance_set@1"]) if bundle else None
    mag_sets, feature_ids, sources = [], set(), []
    for item in plan["products"]:
        rows, source = _verify_product(item, schemas, abundance_digest)
        sources.append({"kind": item["kind"], **source})
        if item["kind"] == "mag_set@1":
            mag_ids = {row["mag_id"] for row in rows}
            if taxonomy := item["artifacts"].get("taxonomy"):
                path = Path(taxonomy[0]["path"])
                old_rows, _ = read(path, ["mag_id"])
                if set(unique(old_rows, "mag_id")) != mag_ids:
                    raise ValueError(f"{path}: retained taxonomy IDs differ from the saved MAG set")
                if file_sha256(path) != taxonomy[0]["sha256"]:
                    raise ValueError(f"{path}: retained taxonomy changed during verification")
            mag_sets.append(mag_ids)
        elif item["kind"] == "mag_features@1":
            feature_ids.update(row["mag_id"] for row in rows)
    if feature_ids and (len(mag_sets) != 1 or not feature_ids <= mag_sets[0]):
        raise ValueError("Saved MAG features contain IDs outside the selected MAG set")
    if native := plan.get("native_mag_abundance"):
        sources.append(_verify_native_abundance(native, schemas["status@1"]))
    atomic_json(output, {"sources": sources, "abundance_set_sha256": abundance_digest})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binding", type=json.loads, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    verify_saved_inputs(args.binding, args.output)


if __name__ == "__main__":
    main()
