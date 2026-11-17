"""RO-Crate of a finished run (``pipeline.py crate --run RUN``), written from the run's own records.

The crate is a directory with ``ro-crate-metadata.json`` (RO-Crate 1.1, JSON-LD) describing:

* the workflow: the frozen release the latest attempt used (``ComputationalWorkflow``, identified by its
  release id);
* the run: one ``CreateAction`` per attempt (start, end, state), with the latest one's inputs and results;
* the products: every file in ``provenance/products.json`` with its SHA-256 (referenced in place, relative
  to the run directory; nothing is copied, so the crate lives inside the run's sibling directory and
  refers back to the run);
* software: the packages recorded for every Conda environment (``SoftwareApplication``);
* databases: name, version and content identity of every database receipt (``Dataset``);
* the run identity and effective configuration (``PropertyValue`` entries).

Raw reads are named by their content identity only. The structure follows the Workflow Run RO-Crate
profiles in spirit; it has **not** been checked with the official validator, and the profile URI below
must be confirmed against the current profile release before a crate is published.
"""

from __future__ import annotations

import json
import os
from pathlib import Path

from control.config import ConfigError

CONTEXT = "https://w3id.org/ro/crate/1.1/context"
# Unconfirmed: check the current Workflow Run Crate profile version before publishing.
PROFILE = "https://w3id.org/ro/wfrun/workflow/0.5"


def read_json(path: Path) -> dict | None:
    try:
        return json.loads(Path(path).read_text())
    except (OSError, ValueError):
        return None


def attempts(run: Path) -> list[dict]:
    found = []
    for record_path in sorted((run / "provenance/attempts").glob("*/record.json")):
        record = read_json(record_path) or {}
        found.append({"id": record_path.parent.name, **record})
    return sorted(found, key=lambda item: item.get("started") or "")


def software_entities(identity: dict) -> list[dict]:
    entities = {}
    for environment, data in sorted((identity.get("environments") or {}).items()):
        for package in [*(data.get("conda") or []), *(data.get("python_distributions") or [])]:
            key = f"#software/{package['name']}@{package.get('version', '')}"
            entity = entities.setdefault(
                key,
                {
                    "@id": key,
                    "@type": "SoftwareApplication",
                    "name": package["name"],
                    "softwareVersion": package.get("version", ""),
                    "environment": [],
                },
            )
            entity["environment"].append(environment)
    return list(entities.values())


def build_crate(run: Path, crate_dir: Path) -> dict:
    run = Path(run).resolve()
    record = read_json(run / "provenance/run.json")
    if record is None:
        raise ConfigError(f"{run} has no recorded run identity", code="RUN003")
    identity = record.get("scientific_identity", {})
    history = attempts(run)
    latest = history[-1] if history else {}
    release = Path(latest.get("release") or "unknown-release")
    products = (read_json(run / "provenance/products.json") or {}).get("files", {})
    to_run = Path(os.path.relpath(run, crate_dir))
    files = [
        {
            "@id": str(to_run / relative),
            "@type": "File",
            "name": relative,
            "sha256": entry.get("sha256", ""),
            **({"contentSize": entry["size"]} if "size" in entry else {}),
        }
        for relative, entry in sorted(products.items())
    ]
    software = software_entities(identity)
    databases = [
        {
            "@id": f"#database/{name}",
            "@type": "Dataset",
            "name": name,
            "version": entry.get("version", ""),
            "identifier": entry.get("content_identity", ""),
        }
        for name, entry in sorted((identity.get("databases") or {}).items())
    ]
    inputs = [
        {"@id": f"#input/{content}", "@type": "File", "name": "input content", "identifier": content}
        for content in identity.get("input_contents") or []
    ]
    workflow = {
        "@id": f"#workflow/{release.name}",
        "@type": ["File", "SoftwareSourceCode", "ComputationalWorkflow"],
        "name": "ViroStack frozen release",
        "identifier": release.name,
        "programmingLanguage": {"@id": "#snakemake"},
    }
    actions = [
        {
            "@id": f"#attempt/{item['id']}",
            "@type": "CreateAction",
            "name": f"attempt {item['id'][:12]}",
            "startTime": item.get("started", ""),
            **({"endTime": item["ended"]} if item.get("ended") else {}),
            "actionStatus": "CompletedActionStatus"
            if item.get("state") == "succeeded"
            else "FailedActionStatus",
            "instrument": {"@id": workflow["@id"]},
        }
        for item in history
    ]
    if actions:
        actions[-1]["object"] = [{"@id": item["@id"]} for item in inputs + databases]
        actions[-1]["result"] = [{"@id": item["@id"]} for item in files]
    root = {
        "@id": "./",
        "@type": "Dataset",
        "name": f"ViroStack run {run.name}",
        "conformsTo": {"@id": PROFILE},
        "mainEntity": {"@id": workflow["@id"]},
        "mentions": [{"@id": item["@id"]} for item in actions],
        "hasPart": [{"@id": item["@id"]} for item in files],
        "identifier": record.get("identity", ""),
    }
    graph = [
        {
            "@id": "ro-crate-metadata.json",
            "@type": "CreativeWork",
            "conformsTo": {"@id": "https://w3id.org/ro/crate/1.1"},
            "about": {"@id": "./"},
        },
        root,
        workflow,
        {
            "@id": "#snakemake",
            "@type": "ComputerLanguage",
            "name": "Snakemake",
            "url": {"@id": "https://snakemake.github.io/"},
        },
        {"@id": PROFILE, "@type": "CreativeWork", "name": "Workflow Run Crate (version unconfirmed)"},
        *actions,
        *files,
        *software,
        *databases,
        *inputs,
    ]
    return {"@context": CONTEXT, "@graph": graph}


def write_crate(run: Path, out: Path, repo: Path) -> list[Path]:
    out.mkdir(parents=True, exist_ok=True)
    crate = build_crate(run, out.resolve())
    path = out / "ro-crate-metadata.json"
    path.write_text(json.dumps(crate, indent=2) + "\n")
    return [path]
