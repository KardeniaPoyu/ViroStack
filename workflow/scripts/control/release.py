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


def source_files(repo, execution_only=False):
    repo = Path(repo)
    files = []
    for root in EXECUTION_ROOTS if execution_only else PUBLIC_ROOTS:
        directory = repo / root
        if directory.exists():
            for path in directory.rglob("*"):
                if any(part in {"__pycache__", ".snakemake", ".pytest_cache"} for part in path.parts): continue
                if path.is_symlink(): raise IdentityError(f"Source symlink is outside the release contract: {path}")
                if path.is_file() and path.name != ".DS_Store": files.append(path)
    if not execution_only:
        files.extend(repo / name for name in PUBLIC_FILES if (repo / name).is_file())
    return sorted(files)


def create_release(repo, destination):
    repo = Path(repo).resolve(); destination = Path(destination).resolve()
    if destination == repo or repo in destination.parents:
        raise IdentityError("Release destination must be outside the source repository")
    for required in ("workflow/Snakefile", "scripts/pipeline.py"):
        if not (repo / required).is_file():
            raise IdentityError(f"Required release source missing: {required}")
    files = {str(p.relative_to(repo)): file_hash(p) for p in source_files(repo)}
    if not files: raise IdentityError("No execution sources to freeze")
    release_id = digest(files)
    output = destination / release_id
    if output.exists(): verify_release(output); return output
    destination.mkdir(parents=True, exist_ok=True)
    import tempfile
    staging = Path(tempfile.mkdtemp(prefix=".preparing-", dir=destination))
    try:
        for relative, expected in files.items():
            target = staging / relative; target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(repo / relative, target)
            if file_hash(target) != expected: raise IdentityError(f"Source changed during freeze: {relative}")
        atomic_json(staging / "release.json", {"schema_version": 1, "release_id": release_id, "files": files})
        verify_release(staging)
        try: staging.rename(output)
        except OSError:
            if not output.is_dir(): raise
            verify_release(output); shutil.rmtree(staging)
        for path in output.rglob("*"):
            if path.is_file(): path.chmod(0o444)
        return output
    except BaseException:
        if staging.exists(): shutil.rmtree(staging)
        raise


def verify_release(repo):
    repo = Path(repo).resolve()
    try: record = json.loads((repo / "release.json").read_text())
    except (OSError, ValueError) as exc:
        raise IdentityError("Execution requires a frozen release; use pipeline.py release/run") from exc
    if record.get("schema_version") != 1 or digest(record.get("files", {})) != record.get("release_id"):
        raise IdentityError("Invalid release manifest")
    for relative, expected in record["files"].items():
        path = repo / relative
        if path.is_symlink() or not path.is_file() or repo not in path.resolve().parents:
            raise IdentityError(f"Unsafe or missing release source: {relative}")
        if file_hash(path) != expected: raise IdentityError(f"Release source modified: {relative}")
    extra = {str(p.relative_to(repo)) for p in source_files(repo)} - set(record["files"])
    if extra: raise IdentityError(f"Unexpected execution files in release: {sorted(extra)}")
    return record


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", type=Path, required=True)
    args = parser.parse_args()
    verify_release(args.verify)
