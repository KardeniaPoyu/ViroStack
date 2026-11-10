"""Per-file result cache keyed by path, size, mtime and inode, kept under the project.

A large input is read once; later runs and resumes reuse the stored result while the file is
unchanged. Set VIROME_FORCE_REHASH=1 (or delete the cache directory) to read everything again.
"""

from __future__ import annotations

import hashlib
import json
import os
import time
from pathlib import Path

from control.identity import atomic_json, file_hash, identify_path

FORCE_ENV = "VIROME_FORCE_REHASH"
HASH_DIR = ".workflow/hashes"
SETTLE_SECONDS = 2.0


def forced() -> bool:
    return os.environ.get(FORCE_ENV, "").strip().lower() in {"1", "true", "yes"}


def stat_key(path: Path) -> dict:
    info = Path(path).stat()
    return {"size": info.st_size, "mtime_ns": info.st_mtime_ns, "inode": info.st_ino}


class StatCache:
    """One small JSON file per cached path; only a file that is stable on disk is cached."""

    def __init__(self, directory: Path) -> None:
        self.directory = Path(directory)

    def entry_path(self, path: Path) -> Path:
        name = hashlib.sha256(str(Path(path).resolve()).encode()).hexdigest()[:40]
        return self.directory / f"{name}.json"

    def get(self, path: Path) -> dict | None:
        """The stored payload when path, size, mtime and inode all still match."""
        if forced():
            return None
        try:
            record = json.loads(self.entry_path(path).read_text())
            current = stat_key(path)
        except (OSError, ValueError):
            return None
        if record.get("path") != str(Path(path).resolve()):
            return None
        if {key: record.get(key) for key in current} != current:
            return None
        payload = record.get("payload")
        return payload if isinstance(payload, dict) else None

    def put(self, path: Path, payload: dict) -> bool:
        """Store payload; a file modified within the last seconds is not cached (still changing)."""
        key = stat_key(path)
        if time.time() - key["mtime_ns"] / 1e9 < SETTLE_SECONDS:
            return False
        record = {"path": str(Path(path).resolve()), **key, "payload": payload}
        try:
            atomic_json(self.entry_path(path), record)
        except OSError:
            return False
        return True


def cached_content_identity(path: Path, project: Path) -> str:
    """Content identity of an input; regular files are hashed once and then reused while unchanged."""
    path = Path(path)
    if not path.is_file():
        return identify_path(path)["content_identity"]
    cache = StatCache(Path(project) / HASH_DIR)
    stored = cache.get(path)
    if stored and stored.get("sha256"):
        return stored["sha256"]
    digest = file_hash(path)
    cache.put(path, {"sha256": digest})
    return digest
