#!/usr/bin/env python3
"""Small checked adapters for independent extension tools; no scheduler logic."""

from __future__ import annotations

import argparse
import subprocess as subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / "workflow/scripts"))
from lib.declared_python import owner_declarations  # noqa: E402
from lib.extension_runtime import require as require, run as run, state as state  # noqa: E402


OWNER_SOURCES = tuple(path for _, path in owner_declarations(REPO, "extension_cli", "extension-cli.json"))


def extension_actions():
    """Load the fixed owner files in the legacy namespace."""
    description = __doc__
    by_position = {}
    declared = set()
    for path in OWNER_SOURCES:
        # Execute these definition-only files in the same namespace legacy imports
        # use, so replacing a helper there also replaces it for an action.
        exec(compile(path.read_bytes(), str(path), "exec"), globals())
        for position, action, function in globals().pop("EXTENSION_ACTIONS"):
            if position in by_position or action in declared or not callable(globals().get(function)):
                raise ValueError(f"Invalid or duplicate extension action: {action}")
            by_position[position] = action, function
            declared.add(action)
    globals()["__doc__"] = description
    return dict(by_position[position] for position in sorted(by_position))


ACTIONS = extension_actions()


def main():
    p = argparse.ArgumentParser(description=__doc__)
    functions = {action: globals()[function] for action, function in ACTIONS.items()}
    p.add_argument("action", choices=functions)
    p.add_argument("--out", required=True)
    p.add_argument("--input")
    p.add_argument("--inputs", nargs="*", default=[])
    p.add_argument("--reads", nargs=2)
    p.add_argument("--database")
    p.add_argument("--index")
    p.add_argument("--nucleotide")
    p.add_argument("--protein")
    p.add_argument("--sample")
    p.add_argument("--status")
    p.add_argument("--catalog")
    p.add_argument("--project")
    p.add_argument("--threads", type=int, default=1)
    p.add_argument("--min-repeats", type=int, default=3)
    p.add_argument("--min-identity", type=float, default=95)
    p.add_argument("--max-mismatch", type=int, default=1)
    p.add_argument("--target", choices=["viruses", "mags"], default="viruses")
    p.add_argument("--antidefense", action="store_true")
    a = p.parse_args()
    if a.threads < 1:
        p.error("--threads must be positive")
    functions[a.action](a)


if __name__ == "__main__":
    main()
