"""Manifest for previously selected geNomad whole-contig calls."""

import json
import re
from pathlib import Path

SHA256 = re.compile(r"[a-f0-9]{64}\Z")
SAMPLE = re.compile(r"[A-Za-z0-9][A-Za-z0-9_.-]*\Z")


def read_candidate_import(path):
    path = Path(path)
    manifest = json.loads(path.read_text(encoding="utf-8"))
    if (
        not isinstance(manifest, dict)
        or set(manifest) != {"schema_version", "tool_version", "samples"}
        or type(manifest["schema_version"]) is not int
        or manifest["schema_version"] != 1
        or not isinstance(manifest["tool_version"], str)
        or not manifest["tool_version"].strip()
        or not isinstance(manifest["samples"], dict)
        or not manifest["samples"]
    ):
        raise ValueError(f"{path}: expected a versioned geNomad candidate manifest")
    for sample, entry in manifest["samples"].items():
        if (
            not SAMPLE.fullmatch(sample)
            or not isinstance(entry, dict)
            or set(entry) != {"assembly_sha256", "path", "sha256", "state"}
            or not isinstance(entry["path"], str)
            or not entry["path"].strip()
            or not isinstance(entry["state"], str)
            or entry["state"] not in {"completed", "no_hits"}
            or any(
                not isinstance(entry[key], str) or not SHA256.fullmatch(entry[key])
                for key in ("sha256", "assembly_sha256")
            )
        ):
            raise ValueError(f"{path}: invalid geNomad candidate entry for {sample}")
    return manifest


def candidate_path(manifest, entry):
    return (Path(manifest).resolve().parent / entry["path"]).resolve()
