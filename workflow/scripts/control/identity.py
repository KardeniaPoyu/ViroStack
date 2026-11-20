"""Run identity and attempt journals, not a replacement for Snakemake locks."""

from __future__ import annotations

import hashlib
import json
import os
import socket
import shutil
import uuid
from datetime import datetime, timezone
from pathlib import Path

from control.errors import ControlError


class IdentityError(ControlError):
    """A run, release, snapshot or profile identity violation."""


def digest(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def file_hash(path):
    result = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for chunk in iter(lambda: handle.read(8 * 1024 * 1024), b""):
            result.update(chunk)
    return result.hexdigest()


def identify_path(path):
    """Content identity; paths are descriptive and not part of the content hash."""
    path = Path(path)
    if path.is_file():
        return {
            "path": str(path.resolve()),
            "content_identity": file_hash(path),
            "bytes": path.stat().st_size,
        }
    if path.is_dir():
        files = {}
        for item in sorted(path.rglob("*")):
            if item.is_symlink():
                raise IdentityError(
                    f"Directory input contains symlink; supply explicit stable files: {item}", code="RES006"
                )
            if item.is_file():
                files[str(item.relative_to(path))] = file_hash(item)
        if not files:
            raise IdentityError(f"Input directory is empty: {path}", code="RES006")
        return {"path": str(path.resolve()), "content_identity": digest(files), "files": files}
    raise IdentityError(f"Input is missing or not a regular file/directory: {path}", code="RES006")


def atomic_json(path, data):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + "." + uuid.uuid4().hex + ".tmp")
    temporary.write_text(json.dumps(data, indent=2, sort_keys=True) + "\n")
    temporary.replace(path)


def now():
    return datetime.now(timezone.utc).isoformat()


def check_submission_receipts(run):
    """An interrupted or uncertain submission must be investigated before retry."""
    directory = Path(run) / "provenance/submissions"
    if not directory.exists():
        return
    if not directory.is_dir():
        raise IdentityError(
            "Submission evidence is not a directory; preserve it and inspect before retry", code="IDN006"
        )
    for submission in sorted(directory.iterdir()):
        if not submission.is_dir():
            raise IdentityError(
                f"Unexpected submission evidence: {submission}; preserve and inspect before retry",
                code="IDN006",
            )
        receipt = submission / "receipt.json"
        try:
            data = json.loads(receipt.read_text())
        except (OSError, ValueError) as exc:
            raise IdentityError(
                f"Submission receipt cannot be verified: {receipt}; check Slurm and preserve evidence before following the maintenance recovery procedure",
                code="IDN006",
            ) from exc
        if (
            not isinstance(data, dict)
            or data.get("schema_version") != 1
            or data.get("state") not in {"submitted", "error"}
        ):
            raise IdentityError(
                f"Unresolved submission receipt: {receipt}; check Slurm and preserve evidence before following the maintenance recovery procedure",
                code="IDN006",
            )
        if data["state"] == "submitted" and not str(data.get("job_id", "")).isdigit():
            raise IdentityError(
                f"Submission receipt has no valid job ID: {receipt}; check Slurm and preserve evidence before following the maintenance recovery procedure",
                code="IDN006",
            )


APPEND_REQUEST = "provenance/append-request.json"
APPEND_RECORD = "append.json"
ADOPT_REQUEST = "provenance/adopt-request.json"
ADOPT_RECORD = "adoption.json"
# pipeline.py run/resume/add hands the controller the options that decide where its jobs run; the
# attempt record keeps them so `status` can print a resume or add that continues the same way.
EXECUTION_VARIABLE = "VIROSTACK_EXECUTION"
EXECUTION_KEYS = ("profile", "cores", "conda_prefix")


def execution_record(profile=None, cores=None, conda_prefix=None):
    """The resolved ``--profile`` path, an explicit ``--cores`` and an explicit ``--conda-prefix``, each
    None when not given (then ``pipeline.py`` uses one local core and the project's environments)."""
    return {
        "profile": str(Path(profile).resolve()) if profile else None,
        "cores": cores,
        "conda_prefix": str(Path(conda_prefix).resolve()) if conda_prefix else None,
    }


def readable_execution(value):
    """``value`` as an execution record, or None when it is not one (absent, older release, edited)."""
    if not isinstance(value, dict) or any(key not in value for key in EXECUTION_KEYS):
        return None
    paths_ok = all(value[key] is None or isinstance(value[key], str) for key in ("profile", "conda_prefix"))
    cores = value["cores"]
    if not paths_ok or not (cores is None or (type(cores) is int and cores > 0)):
        return None
    return {key: value[key] for key in EXECUTION_KEYS}


def execution_environment(record, environ=None):
    """The controller's environment: this process's, plus the execution record."""
    return {**(os.environ if environ is None else environ), EXECUTION_VARIABLE: json.dumps(record)}


def execution_from_environment():
    """The execution record ``pipeline.py`` handed this controller; None for Snakemake started otherwise."""
    try:
        return readable_execution(json.loads(os.environ.get(EXECUTION_VARIABLE) or "null"))
    except ValueError:
        return None


def begin_attempt(run, scientific_identity, effective_config, release, accept_change=None, until=()):
    """Start an attempt; ``accept_change`` may authorise a changed identity as an append.

    ``until`` lists Snakemake ``--until`` targets: such an attempt delivers only part of the run.
    The record also keeps ``execution``, the options ``pipeline.py`` started the controller with
    (``EXECUTION_VARIABLE``; null when it did not). Records written before that field exist still load.
    """
    run = Path(run)
    check_submission_receipts(run)
    expected = digest(scientific_identity)
    record_path = run / "provenance/run.json"
    appended = None
    if record_path.exists():
        old = json.loads(record_path.read_text())
        if old.get("identity") != expected:
            if accept_change is not None:
                appended = accept_change(run, old, scientific_identity)
            if appended is None:
                # Raised inside Snakemake's onstart, where pipeline.py cannot print the NEXT line.
                raise IdentityError(
                    "[IDN002] Scientific identity changed since this run began (code, module defaults, "
                    "configuration, inputs or databases). Do not start a new attempt with this code. "
                    "To continue with the code the run started with, start "
                    "`python RELEASE/scripts/pipeline.py resume --config CONFIG` from the run's frozen "
                    "release (`identity.release.path` in `pipeline.py status --run RUN --json`); "
                    "otherwise use a new run or `extend --from-run`. "
                    "Full NEXT step: docs/usage/errors.md#idn002",
                    code="IDN002",
                )
    elif run.exists():
        unowned = [p for p in run.iterdir() if p.name not in {".snakemake"}]
        if unowned:
            raise IdentityError(
                f"Run directory contains unowned files; choose a new run: {run}", code="IDN003"
            )
    run.mkdir(parents=True, exist_ok=True)
    guard = run / ".writer"
    try:
        guard.mkdir()
    except FileExistsError as exc:
        raise IdentityError(
            f"Run writer guard exists: {guard}; verify the prior process/job, do not auto-unlock",
            code="IDN004",
        ) from exc
    attempt = uuid.uuid4().hex
    owner = {
        "attempt": attempt,
        "pid": os.getpid(),
        "hostname": socket.gethostname(),
        "slurm_job_id": os.environ.get("SLURM_JOB_ID"),
        "started": now(),
    }
    try:
        atomic_json(guard / "owner.json", owner)
        previous = run / "provenance/latest-attempt.json"
        if previous.is_file() and (run / "logs").exists():
            prior_id = json.loads(previous.read_text())["attempt"]
            prior_logs = run / "provenance/attempts" / prior_id / "logs"
            if prior_logs.exists():
                raise IdentityError(
                    "Previous attempt log archive already exists; inspect before retry", code="IDN007"
                )
            shutil.move(str(run / "logs"), str(prior_logs))
        if not record_path.exists():
            atomic_json(
                record_path,
                {
                    "schema_version": 1,
                    "output_schema_version": 1,
                    "identity": expected,
                    "scientific_identity": scientific_identity,
                    "created": now(),
                },
            )
        directory = run / "provenance/attempts" / attempt
        if appended is not None and appended.get("kind") == "adoption":
            record_adoption(run, old, expected, scientific_identity, attempt, appended)
        elif appended is not None:
            record_append(run, old, expected, scientific_identity, attempt, appended)
        atomic_json(
            directory / "record.json",
            {
                **owner,
                "state": "running",
                "release": str(release),
                "until": list(until),
                "execution": execution_from_environment(),
            },
        )
        atomic_json(directory / "effective-config.json", effective_config)
        for name in ("results", "work", "logs", "report"):
            (run / name).mkdir(exist_ok=True)
    except BaseException:
        # Leave owner evidence on unexpected initialization failure; no blind recovery.
        raise
    return attempt


def record_append(run, old, expected, scientific_identity, attempt, appended):
    """Move the run to its appended identity; the previous identity stays in identity_history."""
    history = old.get("identity_history", []) + [
        {
            "identity": old["identity"],
            "scientific_identity": old["scientific_identity"],
            "replaced": now(),
            "by_attempt": attempt,
            "appended_modules": appended["modules"],
        }
    ]
    atomic_json(run / "provenance/attempts" / attempt / APPEND_RECORD, appended)
    atomic_json(
        run / "provenance/run.json",
        {
            **old,
            "identity": expected,
            "scientific_identity": scientific_identity,
            "identity_history": history,
        },
    )
    (run / APPEND_REQUEST).unlink()


def record_adoption(run, old, expected, scientific_identity, attempt, adoption):
    """Move the run to the adopted release's identity; the previous identity stays in identity_history."""
    history = old.get("identity_history", []) + [
        {
            "identity": old["identity"],
            "scientific_identity": old["scientific_identity"],
            "replaced": now(),
            "by_attempt": attempt,
            "adopted_release": adoption["to_release"],
            "changed_files": adoption["changed_files"],
        }
    ]
    atomic_json(run / "provenance/attempts" / attempt / ADOPT_RECORD, adoption)
    atomic_json(
        run / "provenance/run.json",
        {
            **old,
            "identity": expected,
            "scientific_identity": scientific_identity,
            "identity_history": history,
        },
    )
    (run / ADOPT_REQUEST).unlink()


def finish_attempt(run, attempt, state):
    if state not in {"succeeded", "failed"}:
        raise IdentityError("Invalid terminal state", code="IDN007")
    run = Path(run)
    directory = run / "provenance/attempts" / attempt
    record = json.loads((directory / "record.json").read_text())
    guard = run / ".writer"
    owner = json.loads((guard / "owner.json").read_text())
    if owner.get("attempt") != attempt:
        raise IdentityError("Writer ownership changed; keep guard", code="IDN007")
    atomic_json(directory / "record.json", {**record, "state": state, "ended": now()})
    atomic_json(run / "provenance/latest-attempt.json", {"attempt": attempt, "state": state})
    (guard / "owner.json").unlink()
    guard.rmdir()


def scientific_identity(ctx):
    from control.release import source_files
    from control.config import ConfigError, SAMPLE_COLUMNS

    code = {str(p.relative_to(ctx.repo)): file_hash(p) for p in source_files(ctx.repo, execution_only=True)}
    inputs = {}
    imports = []
    sample_table = Path(ctx.config["samples"]) if ctx.config.get("samples") is not None else None
    from control.products import verify_import
    from control.statcache import cached_content_identity

    for path in sorted(ctx.input_paths):
        if path == sample_table:
            continue
        imported = verify_import(path)
        content = cached_content_identity(path, ctx.project)
        if imported:
            imports.append({"content_identity": content, "run_identity": imported["run_identity"]})
        inputs[str(path)] = content
    resources = {}
    for req in ctx.requirements:
        if req["kind"] != "database":
            continue
        entry = ctx.databases[req["name"]]
        path = Path(entry["path"])
        if not path.exists():
            raise ConfigError(f"Database missing: {req['name']} at {path}", code="RES002")
        if not entry.get("version"):
            raise ConfigError(f"databases.{req['name']}.version is required for execution", code="RES001")
        if path.is_file():
            identity = identify_path(path)
        else:
            manifest = entry.get("manifest")
            if not manifest:
                raise ConfigError(
                    f"databases.{req['name']}.manifest is required: validate/register the database first",
                    code="RES003",
                )
            identity = json.loads(Path(manifest).read_text())
            if identity.get("path") != str(path.resolve()) or not identity.get("content_identity"):
                raise ConfigError(
                    f"Database receipt does not identify {req['name']} at {path}", code="RES003"
                )
            if str(identity.get("version")) != str(entry["version"]):
                raise ConfigError(f"Database version differs from receipt: {req['name']}", code="RES003")
            files = identity.get("files", {})
            if not files:
                raise ConfigError(f"Database receipt has no verified files: {req['name']}", code="RES003")
            if (
                identity.get("schema_version") != 2
                or identity.get("resource") != req["name"]
                or identity.get("identity_scope") != "complete_directory"
                or identity.get("validation_level") != "content_verified"
            ):
                raise ConfigError(
                    f"Database receipt is not a complete-directory schema 2 receipt: {req['name']}; register again to a new receipt path",
                    code="RES003",
                )
            if req["name"] == "dvf_models":
                from databases.manage import validate_dvf_models, ResourceError

                try:
                    required = validate_dvf_models(path)
                except ResourceError as exc:
                    raise ConfigError(str(exc), code="RES003") from exc
                if not required <= set(files):
                    raise ConfigError(
                        "DVF receipt is missing the selected models or calibration files; register again",
                        code="RES003",
                    )
            payload = {"files": files, "directories": identity.get("directories")}
            if (
                not isinstance(payload["directories"], list)
                or digest(payload) != identity["content_identity"]
            ):
                raise ConfigError(
                    f"Database receipt aggregate identity mismatch: {req['name']}", code="RES003"
                )
            from databases import receipt_check

            try:
                problems = receipt_check.verify_against_receipt(path, identity)
            except OSError as exc:
                raise ConfigError(f"Database content cannot be verified: {exc}", code="RES004") from exc
            if problems:
                raise ConfigError(
                    f"Database content changed ({req['name']}): "
                    + "; ".join(problems[:5])
                    + ". Check it with `manage.py verify --receipt RECEIPT --full`; "
                    "register again if the change is intended.",
                    code="RES004",
                )
        resources[req["name"]] = {
            "version": entry["version"],
            "content_identity": identity["content_identity"],
        }

    def normalize(value):
        if isinstance(value, dict):
            return {k: normalize(v) for k, v in value.items()}
        if isinstance(value, list):
            return [normalize(v) for v in value]
        if isinstance(value, str):
            path = Path(value)
            if not path.is_absolute():
                path = ctx.project / path
            resolved = str(path.resolve())
            if resolved in inputs:
                return {"content_identity": inputs[resolved]}
        return value

    # Preserve which selected input belongs to each sample and role; ignore the
    # snapshot filename, which changes with non-scientific configuration edits.
    samples = {}
    for name, row in sorted(ctx.sample_rows.items()):
        samples[name] = {
            key: normalize(value)
            for key, value in sorted(row.items())
            if key != "sample"
            and (key not in SAMPLE_COLUMNS or (value and str(Path(value).resolve()) in inputs))
        }
    assets = []
    source = getattr(ctx, "source", None)
    if source and (Path(source).parent / "configuration.json").is_file():
        # The manifest is verified on entry; preserve source-directory membership
        # and content but do not bind identity to the directory's absolute path.
        record = json.loads((Path(source).parent / "configuration.json").read_text())
        assets = sorted(digest(files) for files in record.get("source_assets", {}).values())
    methods = normalize({name: item for name, item in ctx.config["modules"].items() if item["enabled"]})
    roles = normalize(
        {
            key: value
            for key, value in ctx.config["inputs"].items()
            if isinstance(value, dict) or value in inputs
        }
    )
    identity = {
        "code": digest(code),
        "assay": ctx.config["assay"],
        "project_id": ctx.config["project"]["id"],
        "modules": methods,
        "samples": samples,
        "input_roles": roles,
        "input_contents": sorted(inputs.values()),
        "source_assets": assets,
        "databases": resources,
        "imports": sorted(imports, key=lambda item: (item["content_identity"], item["run_identity"])),
    }

    bound = getattr(ctx, "bound_products", {})
    if bound:
        identity["product_sources"] = {
            name: {
                "type": product.kind,
                "origin": product.origin,
                "files": normalize(product.files)
                if product.origin == "imported"
                else {
                    role: Path(path).relative_to(ctx.run).as_posix() for role, path in product.files.items()
                },
            }
            for name, product in sorted(bound.items())
        }
    return identity


def reconcile_environments(current, prior, append=False):
    """A retry can schedule fewer jobs, but every scheduled environment must match.

    An append attempt may add environments for rules the run did not have before.
    """
    if prior is None:
        return current
    added = {}
    for name, packages in current.items():
        if append and name not in prior:
            added[name] = packages
        elif prior.get(name) != packages:
            raise IdentityError(
                "Installed Conda environment changed or was not in the original run: " + name, code="IDN008"
            )
    return {**prior, **added}


def identify_environment(address):
    """Record Conda metadata and installed Python distribution metadata, without executing it."""
    from email.parser import BytesParser

    address = Path(address).resolve()
    packages = []
    for meta in sorted((address / "conda-meta").glob("*.json")):
        item = json.loads(meta.read_text())
        packages.append({key: item.get(key) for key in ("name", "version", "build", "sha256", "md5")})
    if not packages:
        raise IdentityError("Cannot verify installed Conda packages: " + str(address), code="IDN009")
    distributions = []
    sites = sorted({*address.glob("lib/python*/site-packages"), *address.glob("lib64/python*/site-packages")})
    for site in sites:
        if not site.is_dir():
            continue
        for pth in sorted(site.glob("*.pth")):
            for line in pth.read_text(encoding="utf-8").splitlines():
                line = line.strip()
                if not line or line.startswith("#"):
                    continue
                if line.startswith(("import ", "import\t")):
                    continue
                referenced = (site / line).resolve()
                if referenced != address and address not in referenced.parents:
                    raise IdentityError(
                        "External Python path in site-packages is unsupported: " + str(pth), code="IDN009"
                    )
        for info in sorted(site.glob("*.dist-info")):
            metadata = info / "METADATA"
            if not metadata.is_file():
                raise IdentityError("Python distribution is missing METADATA: " + str(info), code="IDN009")
            parsed = BytesParser().parsebytes(metadata.read_bytes(), headersonly=True)
            name, version = parsed.get("Name"), parsed.get("Version")
            if not name or not version:
                raise IdentityError(
                    "Python distribution has invalid name/version: " + str(info), code="IDN009"
                )
            direct = info / "direct_url.json"
            if direct.exists():
                try:
                    direct_info = json.loads(direct.read_text())
                    if not isinstance(direct_info, dict) or not isinstance(
                        direct_info.get("dir_info", {}), dict
                    ):
                        raise ValueError("invalid direct_url metadata")
                except (OSError, ValueError) as exc:
                    raise IdentityError(
                        "Invalid Python direct_url metadata: " + str(info), code="IDN009"
                    ) from exc
            distributions.append(
                {
                    "location": str(info.relative_to(address)),
                    "name": name,
                    "version": version,
                    "metadata_sha256": file_hash(metadata),
                    "record_sha256": file_hash(info / "RECORD") if (info / "RECORD").is_file() else None,
                    "direct_url_sha256": file_hash(direct) if direct.is_file() else None,
                }
            )
    return {"conda": packages, "python_distributions": distributions}
