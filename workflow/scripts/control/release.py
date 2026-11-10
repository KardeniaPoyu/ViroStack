"""Freeze the actual execution sources into an independently verified release."""

from __future__ import annotations

import argparse
import json
import shutil
import sys
from pathlib import Path

if __package__ in {None, ""}:
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from control.identity import IdentityError, atomic_json, digest, file_hash

EXECUTION_ROOTS = ("workflow", "scripts", "config", "resources", "profiles")
PUBLIC_ROOTS = EXECUTION_ROOTS + ("docs", "skills", "examples")
PUBLIC_FILES = ("README.md", "AGENTS.md", "CONTRIBUTING.md", "LICENSE", "CITATION.cff", "CHANGELOG.md")

# These names represent user run state rather than executable source. Model
# implementations in directories called "models" are legitimate code; model
# weights themselves are rejected by extension below.
USER_ARTIFACT_DIRS = {"runs", "results", "support", ".workflow", ".ssh", ".aws"}
ROOT_ARTIFACT_DIRS = USER_ARTIFACT_DIRS | {"raw_data", "reads", "models", "work", "logs"}
READ_EXTENSIONS = (".fastq", ".fq", ".fasta", ".fa", ".fna", ".bam", ".cram", ".sam", ".pod5")
MODEL_EXTENSIONS = (
    ".pt",
    ".pth",
    ".ckpt",
    ".h5",
    ".hdf5",
    ".onnx",
    ".pkl",
    ".pickle",
    ".joblib",
    ".safetensors",
    ".npz",
    ".model",
    ".tflite",
    ".keras",
    ".weights",
    ".gguf",
)
SECRET_NAMES = {
    ".env",
    ".netrc",
    ".pypirc",
    ".npmrc",
    "credentials",
    "credentials.json",
    "credentials.yaml",
    "credentials.yml",
    "secrets.json",
    "secrets.yaml",
    "secrets.yml",
    "id_rsa",
    "id_ed25519",
    "id_ecdsa",
    "private_key",
    "private-key",
    ".secrets",
    "secrets",
    "credentials.txt",
    "access_token",
    "api_key",
}
SECRET_EXTENSIONS = (".pem", ".key", ".p12", ".pfx", ".kdbx")


def unsafe_source_path(path, repo):
    relative = path.relative_to(repo)
    if any(part.lower() in USER_ARTIFACT_DIRS for part in relative.parts[:-1]):
        return True
    if path.is_dir():
        return path.name.lower() in USER_ARTIFACT_DIRS
    name = path.name.lower()
    if name in SECRET_NAMES or name.endswith(SECRET_EXTENSIONS):
        return True
    if name.startswith(".env.") and name not in {".env.example", ".env.sample", ".env.template"}:
        return True
    base = name
    for suffix in (".gz", ".bz2", ".xz", ".zst"):
        if base.endswith(suffix):
            base = base[: -len(suffix)]
            break
    if base.endswith(".bin") and any(part.lower() in {"models", "weights"} for part in relative.parts[:-1]):
        return True
    return base.endswith(READ_EXTENSIONS + MODEL_EXTENSIONS)


def source_files(repo, execution_only=False):
    repo = Path(repo).resolve()
    files = []
    # Also reject obvious data at the repository root, even though root-level
    # user directories are never part of the release payload.
    for path in repo.iterdir():
        if path.name == ".DS_Store":
            continue
        if (path.is_dir() and path.name.lower() in ROOT_ARTIFACT_DIRS) or (
            path.is_file() and unsafe_source_path(path, repo)
        ):
            raise IdentityError(
                f"User data, output, model or credential cannot be packaged in a release: {path}",
                code="REL001",
            )
    for root in EXECUTION_ROOTS if execution_only else PUBLIC_ROOTS:
        directory = repo / root
        if directory.is_symlink():
            raise IdentityError(f"Source symlink is outside the release contract: {directory}", code="REL001")
        if directory.exists():
            for path in directory.rglob("*"):
                if any(part in {"__pycache__", ".snakemake", ".pytest_cache"} for part in path.parts):
                    continue
                if path.is_symlink():
                    raise IdentityError(
                        f"Source symlink is outside the release contract: {path}", code="REL001"
                    )
                if path.name == ".DS_Store":
                    continue
                if unsafe_source_path(path, repo):
                    raise IdentityError(
                        f"User data, output, model or credential cannot be packaged in a release: {path}",
                        code="REL001",
                    )
                if path.is_file():
                    files.append(path)
    if not execution_only:
        for name in PUBLIC_FILES:
            path = repo / name
            if path.is_symlink():
                raise IdentityError(f"Source symlink is outside the release contract: {path}", code="REL001")
            if path.is_file():
                if repo not in path.resolve().parents:
                    raise IdentityError(f"Source is outside the release repository: {path}", code="REL001")
                files.append(path)
    return sorted(files)


def create_release(repo, destination):
    repo = Path(repo).resolve()
    destination = Path(destination).resolve()
    if destination == repo or repo in destination.parents:
        raise IdentityError("Release destination must be outside the source repository", code="REL002")
    for root in PUBLIC_ROOTS:
        if (repo / root).is_symlink():
            raise IdentityError(
                f"Source symlink is outside the release contract: {repo / root}", code="REL001"
            )
    for required in ("workflow/Snakefile", "scripts/pipeline.py"):
        if not (repo / required).is_file():
            raise IdentityError(f"Required release source missing: {required}", code="REL003")
    files = {str(p.relative_to(repo)): file_hash(p) for p in source_files(repo)}
    if not files:
        raise IdentityError("No execution sources to freeze", code="REL003")
    release_id = digest(files)
    output = destination / release_id
    if output.exists():
        verify_release(output)
        return output
    destination.mkdir(parents=True, exist_ok=True)
    import tempfile

    staging = Path(tempfile.mkdtemp(prefix=".preparing-", dir=destination))
    try:
        for relative, expected in files.items():
            target = staging / relative
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(repo / relative, target)
            if file_hash(target) != expected:
                raise IdentityError(f"Source changed during freeze: {relative}", code="REL003")
        atomic_json(staging / "release.json", {"schema_version": 1, "release_id": release_id, "files": files})
        verify_release(staging)
        try:
            staging.rename(output)
        except OSError:
            if not output.is_dir():
                raise
            verify_release(output)
            shutil.rmtree(staging)
        for path in output.rglob("*"):
            if path.is_file():
                path.chmod(0o444)
        return output
    except BaseException:
        if staging.exists():
            shutil.rmtree(staging)
        raise


def verify_release(repo):
    repo = Path(repo).resolve()
    try:
        record = json.loads((repo / "release.json").read_text())
    except (OSError, ValueError) as exc:
        raise IdentityError(
            "Execution requires a frozen release; use pipeline.py release/run", code="REL004"
        ) from exc
    if record.get("schema_version") != 1 or digest(record.get("files", {})) != record.get("release_id"):
        raise IdentityError("Invalid release manifest", code="REL004")
    for relative, expected in record["files"].items():
        path = repo / relative
        if path.is_symlink() or not path.is_file() or repo not in path.resolve().parents:
            raise IdentityError(f"Unsafe or missing release source: {relative}", code="REL004")
        if file_hash(path) != expected:
            raise IdentityError(f"Release source modified: {relative}", code="REL004")
    extra = {str(p.relative_to(repo)) for p in source_files(repo)} - set(record["files"])
    if extra:
        raise IdentityError(f"Unexpected execution files in release: {sorted(extra)}", code="REL004")
    return record


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", type=Path, required=True)
    args = parser.parse_args()
    verify_release(args.verify)
