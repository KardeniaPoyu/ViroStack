#!/usr/bin/env python3
"""Versioned reference preparation; never submits jobs or executes shell config."""

from __future__ import annotations

import argparse
import contextlib
import hashlib
import json
import math
import os
import platform
from pathlib import Path, PurePosixPath
import re
import shutil
import socket
import sqlite3
import stat
import subprocess
import sys
import tarfile
import time
import urllib.error
import urllib.parse
import urllib.request
import uuid
import zipfile

import yaml

SOURCE_CHECKOUT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from databases import config_entry, content_checks, receipt_check, tool_setup  # noqa: E402

DEFAULT_REGISTRY = SOURCE_CHECKOUT / "resources" / "databases" / "registry.yaml"


class ResourceError(ValueError):
    """A resource is absent, incomplete, incompatible, or unsafe to prepare."""


def ensure_external_destination(path: Path) -> None:
    """Keep prepared resources and receipts outside this execution checkout."""
    destination = Path(path).resolve()
    checkout = SOURCE_CHECKOUT.resolve()
    if destination == checkout or checkout in destination.parents:
        raise ResourceError(
            "Database outputs and receipts must be outside the source checkout; choose an external resource root or receipt path"
        )


def validate_prepare_root(root: Path, name: str, version: str) -> None:
    root = Path(root)
    for component in (root, *root.parents):
        if component.is_symlink():
            raise ResourceError(f"Resource root path contains a symlink: {component}")
    root = root.resolve()
    stage_parent = root / ".staging"
    stage = stage_parent / f"{name}-{version}"
    logdir = root / ".logs"
    for destination in (
        root,
        root / name / version,
        stage,
        root / ".locks" / f"{name}-{version}.lock",
        logdir,
        logdir / f"{name}-{version}.log",
    ):
        ensure_external_destination(destination)
    if any(path.is_symlink() for path in (root / name, root / name / version, root / ".locks", logdir)):
        raise ResourceError("Resource destination must not be a symlink; preserve it for diagnosis")
    if stage_parent.is_symlink() or stage.is_symlink():
        raise ResourceError("Staging directory must not be a symlink; preserve it for diagnosis")
    if stage.exists():
        if not stage.is_dir():
            raise ResourceError("Existing staging path is not a directory")
        for item in stage.rglob("*"):
            if item.is_symlink():
                raise ResourceError(f"Staging contains a symlink; preserve it for diagnosis: {item}")


def validate_operation_root(operation_root: Path, resource_root: Path) -> None:
    operation_root = Path(operation_root)
    for component in (operation_root, *operation_root.parents):
        if component.is_symlink():
            raise ResourceError(f"Operation path contains a symlink: {component}")
    operation_root = operation_root.resolve()
    resource_root = Path(resource_root).resolve()
    ensure_external_destination(operation_root)
    if (
        operation_root == resource_root
        or operation_root in resource_root.parents
        or resource_root in operation_root.parents
    ):
        raise ResourceError("Operation root must be separate from the canonical resource root")


def validate_staging_destination(stage: Path, target: Path) -> None:
    stage = stage.resolve()
    destination = target.resolve()
    if destination != stage and stage not in destination.parents:
        raise ResourceError("Staging write resolves outside its validated directory")
    ensure_external_destination(destination)


def digest(path: Path) -> str:
    result = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            result.update(block)
    return result.hexdigest()


def resource_payload(path: Path, *, hash_files: bool = True) -> dict:
    """Record every directory member; reject links and special files explicitly."""
    path = Path(path)
    files, directories = {}, []
    if path.is_file():
        files[path.name] = {"size": path.stat().st_size}
        if hash_files:
            files[path.name]["sha256"] = digest(path)
    elif path.is_dir():

        def fail_walk(error):
            raise ResourceError(f"Cannot enumerate resource directory: {error}") from error

        for root, names, filenames in os.walk(path, followlinks=False, onerror=fail_walk):
            for name in sorted(names + filenames):
                item = Path(root) / name
                mode = item.lstat().st_mode
                relative = item.relative_to(path).as_posix()
                if stat.S_ISDIR(mode):
                    directories.append(relative)
                elif stat.S_ISREG(mode):
                    files[relative] = {"size": item.stat().st_size}
                    if hash_files:
                        files[relative]["sha256"] = digest(item)
                else:
                    raise ResourceError(f"Resource contains a symlink or special file: {item}")
    else:
        raise ResourceError(f"Resource is not a regular file or directory: {path}")
    return {"files": files, "directories": sorted(directories)}


def load_registry(path: Path) -> dict:
    """Resources of a registry file. The registry a checkout ships also gets the recipes of its
    modules added as directories (``modules/<name>/databases.yaml``, same format); a resource name
    defined twice is an error. A project's own registry file is read as it is."""
    path = Path(path)
    resources = read_registry_file(path)
    ranked = {}
    for extra in module_registries(path):
        recipes = read_registry_file(extra)
        module = yaml.safe_load((extra.parent / "module.yaml").read_text())
        order = module.get("database_order", {})
        if not isinstance(order, dict) or not order.keys() <= recipes.keys():
            raise ResourceError(f"{extra}: database_order names unknown recipes")
        for name, spec in recipes.items():
            if name in resources:
                raise ResourceError(f"{extra}: resource {name} is already defined; resource names are unique")
            resources[name] = spec
            if name in order:
                rank = order[name]
                if type(rank) is not int or rank < 1 or rank in ranked:
                    raise ResourceError(f"{extra}: resource {name} needs a unique positive order")
                ranked[rank] = name
    first = [ranked[rank] for rank in sorted(ranked)]
    resources = {
        name: resources[name] for name in (*first, *(name for name in resources if name not in first))
    }
    return resources


def module_registries(path: Path) -> list[Path]:
    """Module recipe files joined to ``path`` when it is a checkout's shipped registry."""
    from control.modules import SHIPPED_REGISTRY, module_files

    resolved = path.resolve()
    repo = resolved.parents[2] if len(resolved.parents) > 2 else resolved.parent
    if resolved != (repo / SHIPPED_REGISTRY).resolve() or not (repo / "workflow").is_dir():
        return []
    return module_files(repo, "databases.yaml")


def read_registry_file(path: Path) -> dict:
    data = yaml.safe_load(path.read_text())
    if not isinstance(data, dict) or data.get("schema_version") != 1:
        raise ResourceError(f"Resource registry requires schema_version: 1 ({path})")
    resources = data.get("resources")
    if not isinstance(resources, dict):
        raise ResourceError(f"Resource registry requires a resources mapping ({path})")
    for name, spec in resources.items():
        if not re.fullmatch(r"[a-z][a-z0-9_-]*", name) or not isinstance(spec, dict):
            raise ResourceError(f"Invalid resource entry: {name}")
        if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", str(spec.get("version", ""))):
            raise ResourceError(f"{name}: a fixed safe version label is required")
        if (
            not isinstance(spec.get("expected"), list)
            or not spec["expected"]
            or not all(isinstance(item, str) for item in spec["expected"])
        ):
            raise ResourceError(f"{name}: explicit expected files are required")
        for pattern in spec["expected"]:
            _relative(pattern)
        for key in ("archive_name", "build_input", "build_output"):
            if key in spec:
                _relative(spec[key])
        if spec.get("sha256") and not re.fullmatch(r"[0-9a-f]{64}", spec["sha256"]):
            raise ResourceError(f"{name}: sha256 must be 64 lowercase hexadecimal characters")
    return resources


BUILDER_ENVIRONMENTS = {
    "none": "core-python",
    "diamond_protein": "diamond",
    "blast_nucleotide": "blast",
    "hmmpress": "hmmer",
}


def builder_environment(spec):
    builder = spec.get("builder", "none")
    if builder not in BUILDER_ENVIRONMENTS:
        raise ResourceError(f"Unsupported builder: {builder}")
    return BUILDER_ENVIRONMENTS[builder]


def validate_dvf_models(path):
    """Validate direct-child model selection and numerical calibration pairs."""
    path = Path(path)
    if not path.is_dir():
        raise ResourceError("DVF models must be a directory")
    required = set()
    for size in ("0.15", "0.3", "0.5", "1"):
        prefix = f"model_siamese_varlen_{size}k"
        children = [p for p in path.iterdir() if p.is_file() and prefix in p.name]
        checkpoints = [p for p in children if p.name.endswith(".pth")]
        preds = [p for p in children if "Y_pred" in p.name]
        labels = [p for p in children if "Y_true" in p.name]
        if any(len(group) != 1 for group in (checkpoints, preds, labels)):
            raise ResourceError(f"DVF {size}k requires exactly one model and matching Y_pred/Y_true files")
        model, pred, label = checkpoints[0], preds[0], labels[0]
        if (
            not re.search(r"_fl\d+", model.name)
            or not re.search(r"_fn\d+", model.name)
            or not re.search(r"_dn\d+", model.name)
        ):
            raise ResourceError(f"DVF {size}k model name lacks architecture parameters")
        if (
            not pred.name.startswith(model.name + "_")
            or not label.name.startswith(model.name + "_")
            or pred.name.replace("Y_pred", "Y_true") != label.name
        ):
            raise ResourceError(f"DVF {size}k calibration files do not match the model and each other")
        try:
            scores = [float(x) for x in pred.read_text().split()]
            truth = [float(x) for x in label.read_text().split()]
        except (OSError, ValueError, UnicodeError) as exc:
            raise ResourceError(f"DVF {size}k calibration contains invalid numbers") from exc
        if not scores or len(scores) != len(truth) or any(not math.isfinite(v) for v in scores + truth):
            raise ResourceError(f"DVF {size}k calibration arrays are empty, nonfinite or different lengths")
        if 1 in truth and truth.index(1) == 0:
            raise ResourceError(f"DVF {size}k calibration yields an empty null distribution")
        required.update(p.name for p in (model, pred, label))
    return required


def _relative(value: str) -> Path:
    path = PurePosixPath(value)
    if path.is_absolute() or ".." in path.parts or not path.parts:
        raise ResourceError(f"Unsafe resource-relative path: {value}")
    return Path(*path.parts)


def get_spec(registry: Path, name: str) -> dict:
    try:
        return load_registry(registry)[name]
    except KeyError as exc:
        raise ResourceError(f"Unknown resource {name}; inspect the registry first") from exc


def resource_route(name: str, spec: dict) -> str:
    """automatic recipe, tool-setup (the tool prepares its own data) or manual."""
    if spec.get("access") == "automatic" and spec.get("source_url"):
        return "automatic"
    if name in tool_setup.TOOL_SETUPS:
        return "tool-setup"
    return "manual"


def plan(spec: dict, name: str, root: Path) -> dict:
    return {
        "resource": name,
        "version": spec["version"],
        "access": spec.get("access", "manual"),
        "source_url": spec.get("source_url"),
        "documentation": spec.get("homepage"),
        "license": spec.get("license"),
        "destination": str(root.resolve() / name / str(spec["version"])),
        "builder": spec.get("builder", "none"),
        "space_bytes": spec.get("space_bytes"),
        "route": resource_route(name, spec),
        "record_expectations": {
            key: spec[key] for key in ("min_records", "expected_records") if spec.get(key)
        },
        "validation_scope": "required files and declared format checks; not a scientific smoke test",
    }


# DRAM writes null for a search channel it did not set up. KEGG needs a licence and UniRef is skipped
# with `--skip_uniref`; DRAM then annotates without them. Every other channel must be set up.
DRAM_OPTIONAL_CHANNELS = ("kegg", "uniref")


def _dram_check(path: Path) -> dict:
    """Check a DRAM CONFIG; return which search channels it sets up and its KO source."""
    config = json.loads((path / "CONFIG").read_text())
    if not config.get("dram_version"):
        raise ResourceError("DRAM CONFIG has no dram_version; do not rewrite the shared CONFIG")
    databases = config.get("search_databases") or {}
    if not databases:
        raise ResourceError("DRAM CONFIG has no search database channels")
    missing = sorted(
        key for key, value in databases.items() if value is None and key not in DRAM_OPTIONAL_CHANNELS
    )
    if missing:
        raise ResourceError(f"DRAM CONFIG has null search database channels: {', '.join(missing)}")
    if databases.get("kegg") is not None:
        ko_source = "kegg"
    elif databases.get("kofam_hmm") is not None and databases.get("kofam_ko_list") is not None:
        ko_source = "kofam"
    else:
        raise ResourceError("DRAM CONFIG has no KO source: set up kegg, or both kofam_hmm and kofam_ko_list")
    # DRAM stores a mapping with loc fields in recent versions.
    for key, value in databases.items():
        location = value.get("loc") if isinstance(value, dict) else value
        if isinstance(location, str) and location:
            declared = Path(location)
            if not declared.is_absolute():
                declared = path / declared
            if not declared.exists():
                raise ResourceError(f"DRAM channel {key} points to a missing file")
    absent = sorted(key for key in DRAM_OPTIONAL_CHANNELS if databases.get(key) is None)
    # DRAM keeps a <channel>_description table for every channel; an absent channel's table is empty.
    may_be_empty = {f"{key}_description" for key in absent}
    sqlite_path = path / "description_db.sqlite"
    try:
        with sqlite3.connect(sqlite_path.resolve().as_uri() + "?mode=ro", uri=True) as db:
            tables = [row[0] for row in db.execute("SELECT name FROM sqlite_master WHERE type='table'")]
            if not tables:
                raise ResourceError("DRAM description database has no tables")
            for table in tables:
                if not re.fullmatch(r"[A-Za-z_][A-Za-z0-9_]*", table):
                    raise ResourceError("Unexpected DRAM description table name")
                empty = db.execute(f'SELECT 1 FROM "{table}" LIMIT 1').fetchone() is None
                if empty and table not in may_be_empty:
                    raise ResourceError(f"DRAM description table {table} is empty")
    except sqlite3.Error as exc:
        raise ResourceError(f"Invalid DRAM description database: {exc}") from exc
    return {
        "dram_version": str(config["dram_version"]),
        "channels_set_up": sorted(key for key, value in databases.items() if value is not None),
        "channels_absent": absent,
        "ko_source": ko_source,
    }


def _content_checks(path: Path, spec: dict, name: str, required: list[str], *, deep: bool) -> dict:
    """Reject HTML/truncated/unpressed files; return computed record counts per file."""
    observed: dict = {}
    pressed = str(spec.get("build_output", "")) if spec.get("builder") == "hmmpress" else ""
    try:
        for rel in required:
            item = path if path.is_file() else path / rel
            count = content_checks.check_file(item, rel, deep=deep)
            content_checks.check_indexes(item, rel, require_hmm_index=bool(pressed) and rel.endswith(pressed))
            if count is not None:
                observed[rel] = count
        if deep:
            matcher = lambda rel, pattern: PurePosixPath(rel).match(pattern)
            content_checks.check_record_expectations(observed, spec, name, matcher)
    except content_checks.ContentError as exc:
        raise ResourceError(f"{name}: {exc}") from exc
    return observed


def validate_resource(path: Path, spec: dict, name: str, *, hash_files: bool = True) -> dict:
    """Read only; returns a receipt, never mutates the resource directory."""
    path = path.resolve()
    if not path.exists():
        raise ResourceError(f"{name}: resource path is missing: {path}")
    required_files = set()
    for pattern in spec["expected"]:
        _relative(pattern)
        if path.is_file():
            matches = [path] if pattern in (".", "*") or path.match(pattern) else []
        else:
            matches = sorted(path.glob(pattern))
        valid = [item for item in matches if item.is_file() and item.stat().st_size > 0]
        if not valid:
            raise ResourceError(f"{name}: missing or empty required file pattern {pattern}")
        for item in valid:
            rel = item.name if path.is_file() else str(item.relative_to(path))
            required_files.add(rel)
    payload_data = resource_payload(path, hash_files=hash_files)
    if name == "dvf_models":
        required = validate_dvf_models(path)
        if not required <= required_files:
            raise ResourceError("DVF registry must include every model and calibration file in its receipt")
    dram = _dram_check(path) if spec.get("validator") == "dram" else None
    if spec.get("validator") == "fasta":
        for rel in required_files:
            item = path if path.is_file() else path / rel
            with item.open("rb") as handle:
                if handle.read(1) != b">":
                    raise ResourceError(f"{name}: {rel} is not an uncompressed FASTA")
    observed = _content_checks(path, spec, name, sorted(required_files), deep=hash_files)
    payload = json.dumps(payload_data, sort_keys=True, separators=(",", ":")).encode()
    extra = (
        {"records_observed": observed, "stat_snapshot": receipt_check.stat_snapshot(path)}
        if hash_files
        else {}
    )
    if dram is not None:
        # Which DRAM search channels exist, for the methods text (e.g. annotated without KEGG and UniRef).
        extra["dram_config"] = dram
    return {
        "schema_version": 2,
        **extra,
        "resource": name,
        "version": str(spec["version"]),
        "path": str(path),
        **payload_data,
        "content_identity": hashlib.sha256(payload).hexdigest() if hash_files else None,
        "validation_level": "content_verified" if hash_files else "structure_checked",
        "identity_scope": "single_file" if path.is_file() else "complete_directory",
        "scientific_smoke": "not_run",
        "upstream_checksum_verified": False,
        "checked_at_unix": time.time(),
    }


def write_receipt(receipt: dict, output: Path) -> None:
    source = Path(receipt["path"]).resolve()
    target = output.resolve()
    ensure_external_destination(target)
    if target == source or (source.is_dir() and source in target.parents):
        raise ResourceError("Receipt must be outside the read-only imported resource")
    output.parent.mkdir(parents=True, exist_ok=True)
    temp = output.with_name(output.name + "." + uuid.uuid4().hex + ".tmp")
    temp.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    try:
        os.link(temp, output)
    except FileExistsError as exc:
        raise ResourceError(
            "Receipt already exists; choose a new receipt path and preserve the old receipt"
        ) from exc
    finally:
        temp.unlink(missing_ok=True)


@contextlib.contextmanager
def resource_lock(root: Path, name: str, version: str):
    lock = root / ".locks" / f"{name}-{version}.lock"
    lock.parent.mkdir(parents=True, exist_ok=True)
    try:
        lock.mkdir()
    except FileExistsError as exc:
        raise ResourceError(f"Resource is locked: {lock}; verify the owner before recovery") from exc
    (lock / "owner.json").write_text(
        json.dumps({"pid": os.getpid(), "host": socket.gethostname(), "started": time.time()})
    )
    try:
        yield
    finally:
        (lock / "owner.json").unlink()
        lock.rmdir()


def _fetch(url: str, archive: Path, sha256: str | None) -> None:
    parsed = urllib.parse.urlsplit(url)
    if parsed.scheme != "https" or parsed.username or parsed.password:
        raise ResourceError("Download sources must be HTTPS URLs without embedded credentials")
    receipt_path = archive.with_name(archive.name + ".download.json")
    if archive.exists():
        if not receipt_path.is_file():
            raise ResourceError("Existing archive has no download receipt; preserve it for diagnosis")
        saved = json.loads(receipt_path.read_text())
        actual = digest(archive)
        if saved.get("url") != url or actual != saved.get("sha256") or (sha256 and actual != sha256):
            raise ResourceError("Existing archive source/checksum mismatch; preserve it for diagnosis")
        return
    part = archive.with_suffix(archive.suffix + ".part")
    partial_receipt = part.with_name(part.name + ".json")
    offset = part.stat().st_size if part.exists() else 0
    previous = json.loads(partial_receipt.read_text()) if partial_receipt.is_file() else {}
    if previous.get("url") != url or (not sha256 and not previous.get("validator")):
        offset = 0
    headers = {"Range": f"bytes={offset}-"} if offset else {}
    if offset and previous.get("validator"):
        headers["If-Range"] = previous["validator"]
    request = urllib.request.Request(url, headers=headers)
    with urllib.request.urlopen(request, timeout=60) as response:
        if urllib.parse.urlsplit(response.geturl()).scheme != "https":
            raise ResourceError("Download redirected away from HTTPS")
        append = offset > 0 and response.status == 206
        if append and not response.headers.get("Content-Range", "").startswith(f"bytes {offset}-"):
            raise ResourceError("Server returned an inconsistent resume range")
        partial_receipt.write_text(
            json.dumps(
                {
                    "url": url,
                    "validator": response.headers.get("ETag") or response.headers.get("Last-Modified"),
                }
            )
        )
        with part.open("ab" if append else "wb") as handle:
            shutil.copyfileobj(response, handle, length=1024 * 1024)
        expected = response.headers.get("Content-Length")
        received = part.stat().st_size - (offset if append else 0)
        if expected is not None and received != int(expected):
            raise ResourceError("Incomplete HTTP response; partial download retained")
    if not part.stat().st_size:
        raise ResourceError("Downloaded archive is empty")
    if sha256 and digest(part) != sha256:
        raise ResourceError("Downloaded archive checksum mismatch; .part retained")
    os.replace(part, archive)
    receipt_path.write_text(
        json.dumps(
            {"url": url, "sha256": digest(archive), "upstream_checksum_verified": bool(sha256)}, indent=2
        )
        + "\n"
    )
    partial_receipt.unlink(missing_ok=True)


def extract(archive: Path, destination: Path, archive_type: str, strip: int = 0) -> None:
    destination.mkdir(parents=True, exist_ok=True)
    if archive_type == "none":
        shutil.copyfile(archive, destination / archive.name)
        return
    if archive_type == "tar.gz":
        with tarfile.open(archive, "r:*") as tar:
            for member in tar:
                if member.name in (".", "./") and member.isdir():
                    continue
                _relative(member.name)
                parts = PurePosixPath(member.name).parts[strip:]
                if not parts:
                    continue
                target = destination.joinpath(*parts)
                if member.isdir():
                    target.mkdir(parents=True, exist_ok=True)
                elif member.isfile():
                    target.parent.mkdir(parents=True, exist_ok=True)
                    stream = tar.extractfile(member)
                    if stream is None:
                        raise ResourceError("Archive file has no content stream")
                    with stream, target.open("wb") as handle:
                        shutil.copyfileobj(stream, handle)
                else:
                    raise ResourceError("Archive links and special files are not accepted")
        return
    if archive_type == "zip":
        with zipfile.ZipFile(archive) as zip_file:
            for item in zip_file.infolist():
                _relative(item.filename)
                if (item.external_attr >> 16) & 0o170000 == 0o120000:
                    raise ResourceError("Archive symlinks are not accepted")
                parts = PurePosixPath(item.filename).parts[strip:]
                if not parts:
                    continue
                target = destination.joinpath(*parts)
                if item.is_dir():
                    target.mkdir(parents=True, exist_ok=True)
                else:
                    target.parent.mkdir(parents=True, exist_ok=True)
                    with zip_file.open(item) as source, target.open("wb") as handle:
                        shutil.copyfileobj(source, handle)
        return
    raise ResourceError(f"Unsupported archive type: {archive_type}")


def build_index(path: Path, spec: dict, threads: int, log: Path) -> None:
    builder = spec.get("builder", "none")
    if builder == "none":
        return
    source = path / _relative(spec["build_input"])
    output = path / _relative(spec["build_output"])
    output.parent.mkdir(parents=True, exist_ok=True)
    commands = {
        "diamond_protein": [
            "diamond",
            "makedb",
            "--in",
            str(source),
            "--db",
            str(output),
            "--threads",
            str(threads),
        ],
        "blast_nucleotide": ["makeblastdb", "-in", str(source), "-dbtype", "nucl", "-out", str(output)],
        "hmmpress": ["hmmpress", str(source)],
    }
    if builder not in commands:
        raise ResourceError(f"Unsupported builder: {builder}; arbitrary shell recipes are not accepted")
    env = dict(
        os.environ,
        OMP_NUM_THREADS="1",
        OPENBLAS_NUM_THREADS="1",
        MKL_NUM_THREADS="1",
        NUMEXPR_NUM_THREADS="1",
        GOMAXPROCS="1",
    )
    temp = path / ".tmp"
    temp.mkdir(exist_ok=True)
    env["TMPDIR"] = str(temp)
    with log.open("a") as handle:
        subprocess.run(commands[builder], check=True, stdout=handle, stderr=subprocess.STDOUT, env=env)


def verified_prepared_resource(final: Path, spec: dict, name: str) -> dict:
    """Check the canonical manifest and complete payload before reusing a version."""
    if final.is_symlink() or not final.is_dir():
        raise ResourceError("Existing resource version is not a regular directory; preserve it for diagnosis")
    manifest, data = final / "manifest.json", final / "data"
    if manifest.is_symlink() or data.is_symlink() or not manifest.is_file() or not data.is_dir():
        raise ResourceError("Existing resource version is incomplete or unknown; preserve it for diagnosis")
    try:
        saved = json.loads(manifest.read_text())
    except (OSError, ValueError) as exc:
        raise ResourceError("Existing resource manifest is invalid; preserve it for diagnosis") from exc
    current = validate_resource(data, spec, name)
    for key, expected in (
        ("schema_version", 2),
        ("resource", name),
        ("version", str(spec["version"])),
        ("path", str(data.resolve())),
        ("identity_scope", "complete_directory"),
        ("validation_level", "content_verified"),
        ("source_url", spec.get("source_url")),
    ):
        if saved.get(key) != expected:
            raise ResourceError(f"Existing resource manifest {key} differs; preserve and investigate")
    if (
        saved.get("content_identity") != current["content_identity"]
        or saved.get("files") != current["files"]
        or saved.get("directories") != current["directories"]
    ):
        raise ResourceError("Existing version has changed since preparation; preserve and investigate")
    archive = final / spec.get("archive_name", "source.tar.gz")
    if archive.is_symlink() or not archive.is_file() or digest(archive) != saved.get("archive_sha256"):
        raise ResourceError("Existing source archive changed or is missing; preserve and investigate")
    if spec.get("sha256") and (
        digest(archive) != spec["sha256"] or not saved.get("upstream_checksum_verified")
    ):
        raise ResourceError("Existing source archive no longer matches the declared checksum")
    return saved


def write_operation_receipt(output: Path, root: Path, name: str, version: str, prepared: dict) -> None:
    output = Path(output)
    validate_operation_root(output.parent, root)
    if output.is_symlink() or output.exists():
        raise ResourceError("Operation receipt already exists; use a fresh operation root")
    canonical = root / name / version / "manifest.json"
    pointer = {
        "schema_version": 1,
        "resource": name,
        "version": version,
        "canonical_manifest": str(canonical),
        "canonical_manifest_sha256": digest(canonical),
        "content_identity": prepared["content_identity"],
    }
    output.parent.mkdir(parents=True, exist_ok=True)
    temp = output.with_name(output.name + "." + uuid.uuid4().hex + ".tmp")
    temp.write_text(json.dumps(pointer, indent=2, sort_keys=True) + "\n")
    try:
        os.link(temp, output)
    except FileExistsError as exc:
        raise ResourceError("Operation receipt already exists; use a fresh operation root") from exc
    finally:
        temp.unlink(missing_ok=True)


def prepare_resource(
    root: Path,
    spec: dict,
    name: str,
    *,
    threads: int = 1,
    fetch_only: bool = False,
    operation_receipt: Path | None = None,
) -> dict:
    validate_prepare_root(root, name, str(spec["version"]))
    root = root.resolve()
    version = str(spec["version"])
    final = root / name / version
    with resource_lock(root, name, version):
        if final.exists() or final.is_symlink():
            saved = verified_prepared_resource(final, spec, name)
            if operation_receipt is not None:
                write_operation_receipt(operation_receipt, root, name, version, saved)
            return saved
        if spec.get("access") != "automatic" or not spec.get("source_url"):
            raise ResourceError(
                f'{name}: manual/existing resource; follow {spec.get("homepage", "the resource instructions")}'
            )
        stage = root / ".staging" / f"{name}-{version}"
        stage.mkdir(parents=True, exist_ok=True)
        validate_prepare_root(root, name, version)
        archive = stage / spec.get("archive_name", "source.tar.gz")
        _relative(spec.get("archive_name", "source.tar.gz"))
        for target in (
            archive,
            archive.with_name(archive.name + ".download.json"),
            archive.with_suffix(archive.suffix + ".part"),
            archive.with_name(archive.name + ".part.json"),
            stage / "data",
            stage / "build.log",
            stage / "manifest.json",
        ):
            validate_staging_destination(stage, target)
        _fetch(spec["source_url"], archive, spec.get("sha256"))
        if fetch_only:
            return {
                "resource": name,
                "version": version,
                "archive": str(archive),
                "sha256": digest(archive),
                "validation_level": "downloaded",
            }
        # Retain a failed unpack/build tree for diagnostics; never publish partial data.
        data = stage / "data"
        if data.exists():
            data.rename(stage / ("failed-data-" + uuid.uuid4().hex))
        extract(archive, data, spec.get("archive", "tar.gz"), int(spec.get("strip_components", 0)))
        build_index(data, spec, threads, stage / "build.log")
        receipt = validate_resource(data, spec, name)
        receipt.update(
            source_url=spec["source_url"],
            archive_sha256=digest(archive),
            upstream_checksum_verified=bool(spec.get("sha256")),
        )
        receipt["path"] = str(final / "data")
        (stage / "manifest.json").write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
        if final.parent.is_symlink():
            raise ResourceError("Resource parent became a symlink before publication; preserve it")
        final.parent.mkdir(parents=True, exist_ok=True)
        if final.exists() or final.is_symlink() or final.parent.is_symlink():
            raise ResourceError("Resource destination appeared before atomic publication; preserve it")
        os.rename(stage, final)
        if operation_receipt is not None:
            write_operation_receipt(operation_receipt, root, name, version, receipt)
        return receipt


def platform_supports_tools() -> bool:
    return platform.system() == "Linux" and platform.machine().lower() in {"x86_64", "amd64"}


def effective_spec(spec: dict, label: str | None) -> dict:
    """Pin a user-supplied registry version with --version without copying the registry."""
    if not label:
        return spec
    tool_setup.validate_label(label)
    if str(spec["version"]) not in ("user-supplied", label):
        raise ResourceError(
            f"--version only pins a user-supplied entry; this one is fixed at {spec['version']}"
        )
    return dict(spec, version=label)


def run_logged(command: list[str], log: Path, env: dict) -> None:
    log.parent.mkdir(parents=True, exist_ok=True)
    with log.open("a") as handle:
        handle.write("$ " + " ".join(command) + "\n")
        handle.flush()
        subprocess.run(command, check=True, stdout=handle, stderr=subprocess.STDOUT, env=env)


def run_tool_setup(
    root: Path,
    spec: dict,
    name: str,
    label: str | None,
    *,
    threads: int = 1,
    conda_exe: str | None = None,
    dry_run: bool = False,
    before=None,
) -> dict:
    """Prepare a resource with the tool's own setup in a pinned environment under the reference root."""
    setup = tool_setup.tool_setup_for(name)
    if not setup.supported:
        raise ResourceError(setup.manual)
    spec_file = tool_setup.env_file(SOURCE_CHECKOUT, setup)
    label = label or tool_setup.default_label(spec_file, setup, time.strftime("%Y%m%d"))
    spec = effective_spec(spec, label)
    validate_prepare_root(root, name, label)
    root = Path(root).resolve()
    conda = tool_setup.find_conda(conda_exe)
    plan_data = tool_setup.build_plan(SOURCE_CHECKOUT, setup, root, label, threads, conda)
    ensure_external_destination(Path(plan_data["environment_prefix"]))
    final = root / name / label
    if final.exists() or final.is_symlink():
        raise ResourceError(
            f'{final} already exists; register {final / "data"} or choose a new --version. '
            'A ready resource is never upgraded or rebuilt in place'
        )
    if dry_run:
        warnings = [] if conda else ["No conda, mamba or micromamba found; commands show a bare conda"]
        return dict(plan_data, execution="dry_run", warnings=warnings)
    if before is not None:
        before(final)
    if conda is None:
        raise ResourceError(
            "No conda, mamba or micromamba found; install one (Conda >= 24.7.1) or pass --conda-exe"
        )
    if not platform_supports_tools():
        raise ResourceError(
            "Tool setup creates a Linux x86_64 environment; use --dry-run here and run it on Linux x86_64"
        )
    with resource_lock(root, name, label):
        stage = root / ".staging" / f"{name}-{label}"
        if stage.exists() or stage.is_symlink():
            raise ResourceError(
                f"Staging directory exists from an earlier attempt: {stage}; "
                "preserve it for diagnosis and choose a new --version"
            )
        stage.mkdir(parents=True)
        log = Path(plan_data["log"])
        scratch = stage / "tmp-setup"
        scratch.mkdir()
        env = dict(os.environ, TMPDIR=str(scratch))
        try:
            if plan_data["create_environment"]:
                run_logged(plan_data["create_environment"], log, env)
            run_logged(plan_data["setup_command"], log, env)
        except (subprocess.CalledProcessError, OSError) as exc:
            raise ResourceError(
                f"Tool setup failed ({exc}); staging {stage} and log {log} were kept"
            ) from exc
        shutil.rmtree(scratch)
        try:
            tidied = tool_setup.tidy_output(setup, stage / "data", log.with_suffix(".records"))
        except (tool_setup.ToolSetupError, OSError) as exc:
            raise ResourceError(f"{exc}; staging {stage} and log {log} were kept") from exc
        receipt = validate_resource(stage / "data", spec, name)
        receipt.update(
            source_url=None,
            archive_sha256=None,
            upstream_checksum_verified=False,
            preparation="tool_setup",
            setup_command=plan_data["setup_command"],
            setup_records=tidied,
            environment_spec=plan_data["environment_spec"],
            environment_spec_sha256=digest(spec_file),
        )
        receipt["path"] = str(final / "data")
        (stage / "manifest.json").write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
        final.parent.mkdir(parents=True, exist_ok=True)
        if final.exists() or final.is_symlink():
            raise ResourceError("Resource destination appeared before atomic publication; preserve it")
        os.rename(stage, final)
    return dict(receipt, execution="completed")


def config_values(path: Path, version: str, manifest: Path) -> dict:
    return {
        "path": str(Path(path).resolve()),
        "version": str(version),
        "manifest": str(Path(manifest).resolve()),
    }


def apply_config(args, name: str, values: dict, *, check_only: bool = False) -> dict | None:
    if not args.write_config:
        return None
    return config_entry.write_config_entry(
        args.write_config, name, values, replace=args.replace, check_only=check_only
    )


def verify_receipt(receipt_path: Path | None, *, full: bool = False) -> dict:
    """Compare a registered resource with its receipt; fast by default, byte-level with full."""
    if receipt_path is None:
        raise ResourceError("verify requires --receipt")
    receipt = json.loads(Path(receipt_path).read_text())
    problems = receipt_check.verify_against_receipt(Path(receipt["path"]), receipt, full=full)
    if problems:
        raise ResourceError("resource differs from its receipt: " + "; ".join(problems[:10]))
    return {
        "status": "matches_receipt",
        "mode": "full_hash" if full else "size_mtime",
        "resource": receipt.get("resource"),
        "files": len(receipt.get("files") or {}),
        "records_observed": receipt.get("records_observed", {}),
    }


def reuse_registration(receipt_path: Path, source: Path, version: str, name: str) -> dict:
    """Retry from a full receipt for this resource, version and source without rewriting it."""
    receipt = json.loads(receipt_path.read_text())
    if (
        receipt.get("schema_version") != 2
        or receipt.get("validation_level") != "content_verified"
        or not receipt.get("content_identity")
        or not receipt.get("files")
        or (receipt.get("resource"), receipt.get("version"), receipt.get("path"))
        != (name, version, str(source.resolve()))
    ):
        raise ResourceError(f"Existing receipt does not match this registration: {receipt_path}")
    verify_receipt(receipt_path)
    return dict(receipt, execution="receipt_reused")


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "action",
        choices=[
            "list",
            "plan",
            "fetch",
            "build",
            "tool-setup",
            "validate",
            "register",
            "check-output-root",
            "verify",
        ],
    )
    parser.add_argument(
        "--registry",
        type=Path,
        default=DEFAULT_REGISTRY,
        help="Resource registry (default: the one in this checkout)",
    )
    parser.add_argument("--resource")
    parser.add_argument("--root", type=Path)
    parser.add_argument("--source", type=Path)
    parser.add_argument("--receipt", type=Path)
    parser.add_argument(
        "--operation-receipt",
        type=Path,
        help="Unique Snakemake-owned receipt outside the canonical resource root",
    )
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument(
        "--expected-version", help="Require this exact registry version (used by the preparation DAG)"
    )
    parser.add_argument(
        "--full",
        action="store_true",
        help="verify: re-hash every byte instead of the fast size/mtime comparison",
    )
    parser.add_argument("--structure-only", action="store_true")
    parser.add_argument(
        "--reuse-receipt",
        action="store_true",
        help="register: reuse a matching full receipt after checking file membership, sizes and mtimes",
    )
    parser.add_argument(
        "--version",
        help="Version label that pins a user-supplied registry entry "
        "(register, validate, tool-setup; no registry copy needed)",
    )
    parser.add_argument(
        "--write-config",
        type=Path,
        metavar="DATABASES_YAML",
        help="After success, add/update this resource (path, version, manifest) in a project databases.yaml",
    )
    parser.add_argument(
        "--replace",
        action="store_true",
        help="Allow --write-config to repoint an entry that names another path (old file kept as .bak)",
    )
    parser.add_argument(
        "--dry-run", action="store_true", help="tool-setup: print the plan and commands, change nothing"
    )
    parser.add_argument(
        "--conda-exe", help="tool-setup: conda, mamba or micromamba executable (default: found on PATH)"
    )
    args = parser.parse_args(argv)
    try:
        if args.reuse_receipt and (args.action != "register" or args.structure_only):
            raise ResourceError("--reuse-receipt requires a full register")
        registry = load_registry(args.registry)
        if args.action == "list":
            result = {
                name: {"version": spec["version"], "access": spec.get("access", "manual")}
                for name, spec in registry.items()
            }
        else:
            if not args.resource or args.resource not in registry:
                raise ResourceError("--resource must name an entry in the registry")
            spec = effective_spec(registry[args.resource], args.version)
            if args.write_config and args.action not in {"register", "build", "tool-setup"}:
                raise ResourceError("--write-config is only valid for register, build and tool-setup")
            if args.expected_version and str(spec["version"]) != args.expected_version:
                raise ResourceError("Requested version differs from the pinned registry version")
            if args.action == "verify":
                result = verify_receipt(args.receipt, full=args.full)
            elif args.action in {"validate", "register"}:
                if args.source is None:
                    raise ResourceError("--source is required")
                if args.action == "register" and args.receipt is None:
                    raise ResourceError("register requires --receipt outside the resource")
                if args.action == "register" and spec["version"] == "user-supplied":
                    raise ResourceError(
                        "Copy the registry and pin the actual resource version before registration"
                    )
                if args.write_config and (args.structure_only or args.action != "register"):
                    raise ResourceError(
                        "--write-config needs a full register (not validate, not --structure-only)"
                    )
                if args.write_config:
                    apply_config(
                        args,
                        args.resource,
                        config_values(args.source, spec["version"], args.receipt),
                        check_only=True,
                    )
                if args.reuse_receipt and args.receipt.is_file():
                    result = reuse_registration(
                        args.receipt, args.source, str(spec["version"]), args.resource
                    )
                else:
                    result = validate_resource(
                        args.source, spec, args.resource, hash_files=not args.structure_only
                    )
                    if args.receipt:
                        write_receipt(result, args.receipt)
                if args.write_config:
                    result["config_update"] = apply_config(
                        args, args.resource, config_values(result["path"], spec["version"], args.receipt)
                    )
            else:
                if args.root is None or args.threads < 1:
                    raise ResourceError("--root and positive --threads are required")
                if args.action == "tool-setup":

                    def precheck(final):
                        apply_config(
                            args,
                            args.resource,
                            config_values(final / "data", final.name, final / "manifest.json"),
                            check_only=True,
                        )

                    result = run_tool_setup(
                        args.root,
                        spec,
                        args.resource,
                        args.version,
                        threads=args.threads,
                        conda_exe=args.conda_exe,
                        dry_run=args.dry_run,
                        before=precheck,
                    )
                    if args.write_config and not args.dry_run:
                        final = args.root.resolve() / args.resource / result["version"]
                        result["config_update"] = apply_config(
                            args,
                            args.resource,
                            config_values(final / "data", result["version"], final / "manifest.json"),
                        )
                elif args.action == "check-output-root":
                    validate_prepare_root(args.root, args.resource, str(spec["version"]))
                    result = {"status": "output_paths_checked"}
                else:
                    if args.operation_receipt and args.action != "build":
                        raise ResourceError("--operation-receipt is only valid for build")
                    if args.write_config and args.action != "build":
                        raise ResourceError("--write-config is only valid for register, build and tool-setup")
                    if args.write_config:
                        final = args.root.resolve() / args.resource / str(spec["version"])
                        apply_config(
                            args,
                            args.resource,
                            config_values(final / "data", spec["version"], final / "manifest.json"),
                            check_only=True,
                        )
                    result = (
                        plan(spec, args.resource, args.root)
                        if args.action == "plan"
                        else prepare_resource(
                            args.root,
                            spec,
                            args.resource,
                            threads=args.threads,
                            fetch_only=args.action == "fetch",
                            operation_receipt=args.operation_receipt,
                        )
                    )
                    if args.write_config:
                        final = args.root.resolve() / args.resource / str(spec["version"])
                        result["config_update"] = apply_config(
                            args,
                            args.resource,
                            config_values(final / "data", spec["version"], final / "manifest.json"),
                        )
        print(json.dumps(result, indent=2, sort_keys=True))
        return 0
    except (ResourceError, OSError, ValueError, subprocess.CalledProcessError, urllib.error.URLError) as exc:
        parser.exit(2, f"Resource preparation failed: {exc}\n")


if __name__ == "__main__":
    raise SystemExit(main())
