"""Freeze the actual execution sources into an independently verified release."""

from __future__ import annotations

import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

if __package__ in {None, ""}:
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from control.identity import IdentityError, atomic_json, digest, file_hash

EXECUTION_ROOTS = ("workflow", "scripts", "config", "resources", "profiles", "modules")
PUBLIC_ROOTS = EXECUTION_ROOTS + ("docs", "skills", "examples")
PUBLIC_FILES = (
    "README.md",
    "AGENTS.md",
    "CLAUDE.md",
    "CONTRIBUTING.md",
    "LICENSE",
    "CITATION.cff",
    "CHANGELOG.md",
    "THIRD_PARTY_NOTICES.md",
)

# User run state and raw data are never source. Model implementations in
# directories called "models" are legitimate code.
USER_ARTIFACT_DIRS = {"runs", "results", "support", ".workflow"}
ROOT_ARTIFACT_DIRS = USER_ARTIFACT_DIRS | {"raw_data", "reads", "models", "work", "logs"}
READ_EXTENSIONS = (".fastq", ".fq", ".fasta", ".fa", ".fna", ".bam", ".cram", ".sam", ".pod5")
# Every release file carries this modification time (1980-01-01 UTC, the zip epoch). Snakemake reruns
# a job whose input is newer than its output, and a run that adopts a newer release reads files the
# release ships (vendored scripts, tables) as inputs: with build-time mtimes every product made from them
# looked outdated. Content, not time, identifies a release.
RELEASE_MTIME = 315532800


def set_release_times(root):
    for path in Path(root).rglob("*"):
        if path.is_file() and not path.is_symlink():
            os.utime(path, (RELEASE_MTIME, RELEASE_MTIME))


def moved_files(old: dict[str, str], new: dict[str, str]) -> dict[str, str]:
    """New path -> old path of files that only moved between two manifests (path -> SHA-256).

    A file moved when its new path is not in ``old``, its old path is not in ``new`` and both have the
    same content; files of equal content are paired one to one in path order. Same content at another
    path is the same code only if nothing finds files relative to it: ``plan_fingerprint.py check``
    proves each move of workflow code (same jobs, same commands) before it lands.
    """
    gone: dict[str, list[str]] = {}
    for path, sha in sorted(old.items()):
        if path not in new:
            gone.setdefault(sha, []).append(path)
    return {path: gone[sha].pop(0) for path, sha in sorted(new.items()) if path not in old and gone.get(sha)}


def unsafe_source_path(path, repo):
    relative = path.relative_to(repo)
    if any(part.lower() in USER_ARTIFACT_DIRS for part in relative.parts[:-1]):
        return True
    if path.is_dir():
        return path.name.lower() in USER_ARTIFACT_DIRS
    base = path.name.lower()
    for suffix in (".gz", ".bz2", ".xz", ".zst"):
        if base.endswith(suffix):
            base = base[: -len(suffix)]
            break
    return base.endswith(READ_EXTENSIONS)


def git_ignored(repo: Path) -> set[Path] | None:
    """Files git ignores in a checkout (for example a local .env); None when repo is not a git checkout."""
    if not (repo / ".git").exists():
        return None
    result = subprocess.run(
        ["git", "-C", str(repo), "ls-files", "-z", "--others", "--ignored", "--exclude-standard"],
        capture_output=True,
        check=False,
    )
    if result.returncode != 0:
        return None
    return {(repo / name).resolve() for name in result.stdout.decode().split("\0") if name}


def source_files(repo, execution_only=False):
    repo = Path(repo).resolve()
    files = []
    # Local secrets and caches are kept out by .gitignore, not by a filename blacklist.
    ignored = git_ignored(repo) or set()
    # Also reject obvious data at the repository root, even though root-level
    # user directories are never part of the release payload.
    for path in repo.iterdir():
        if path.name == ".DS_Store":
            continue
        if (path.is_dir() and path.name.lower() in ROOT_ARTIFACT_DIRS) or (
            path.is_file() and unsafe_source_path(path, repo)
        ):
            raise IdentityError(
                f"User data or output cannot be packaged in a release: {path}",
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
                        f"User data or output cannot be packaged in a release: {path}",
                        code="REL001",
                    )
                if path.is_file() and path.resolve() not in ignored:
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
        set_release_times(output)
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
