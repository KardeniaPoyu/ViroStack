"""Helpers shared by the existing extension operations."""

from __future__ import annotations

import json
import subprocess
from pathlib import Path

from lib.producer_states import producer_record


def run(argv, **kwargs):
    print("+", " ".join(map(str, argv)), flush=True)
    return subprocess.run(list(map(str, argv)), check=True, **kwargs)


def state(path, status, **details):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(producer_record(status, **details), indent=2) + "\n")


def require(path):
    path = Path(path)
    if not path.is_file() or not path.stat().st_size:
        raise ValueError("Missing or empty tool output: " + str(path))
    return path
