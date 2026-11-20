"""Read identity records for reuse of archived MinCED arrays on an unchanged assembly."""

import json
import re
from pathlib import Path

OUTPUTS = ("spacers", "arrays")
ID_STYLES = {"minced_raw", "sample_prefix"}
SHA256 = re.compile(r"[a-f0-9]{64}")
SAMPLE_ID = re.compile(r"[A-Za-z0-9][A-Za-z0-9_.-]*")


def valid_hash(value):
    return isinstance(value, str) and SHA256.fullmatch(value) is not None


def read_array_manifest(path):
    """Return the per-sample recorded input and output identities."""
    path = Path(path)
    record = json.loads(path.read_text(encoding="utf-8"))
    if (
        not isinstance(record, dict)
        or type(record.get("schema_version")) is not int
        or record["schema_version"] != 1
    ):
        raise ValueError(f"{path}: expected CRISPR array manifest schema version 1")
    samples = record.get("samples")
    if not isinstance(samples, dict) or not samples:
        raise ValueError(f"{path}: expected nonempty samples object")
    for name, entry in samples.items():
        if not SAMPLE_ID.fullmatch(name) or not isinstance(entry, dict):
            raise ValueError(f"{path}: invalid sample entry {name!r}")
        if not valid_hash(entry.get("assembly_sha256")):
            raise ValueError(f"{path}: missing or invalid assembly SHA-256 for {name}")
        version = entry.get("minced_version")
        if not isinstance(version, str) or not version.strip():
            raise ValueError(f"{path}: expected the recorded MinCED version for {name}")
        repeats = entry.get("min_repeats")
        if type(repeats) is not int or repeats <= 0:
            raise ValueError(f"{path}: expected recorded MinCED min_repeats for {name}")
        if not isinstance(entry.get("spacer_id_style"), str) or entry["spacer_id_style"] not in ID_STYLES:
            raise ValueError(f"{path}: set spacer_id_style to minced_raw or sample_prefix for {name}")
        for role in OUTPUTS:
            item = entry.get(role)
            if not (
                isinstance(item, dict)
                and isinstance(item.get("path"), str)
                and item["path"].strip()
                and valid_hash(item.get("sha256"))
            ):
                raise ValueError(f"{path}: expected {role} path and SHA-256 for {name}")
    return samples


def array_paths(manifest, entry):
    """Resolve files relative to the manifest that describes them."""
    folder = Path(manifest).resolve().parent
    return {role: (folder / entry[role]["path"]).resolve() for role in OUTPUTS}
