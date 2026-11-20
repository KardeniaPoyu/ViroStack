#!/usr/bin/env python3
"""Build the DeepVirFinder protocol script that runs: the pinned upstream ``dvf.py`` plus our patch.

The upstream file (commit 6bc7895 of github.com/secdio/DeepVirFinder_protocol) is not redistributed with
the workflow. This checks the user's copy against the recorded upstream SHA-256, applies
``vendor/deepvirfinder/viro-stack.patch`` (two marked changes) and checks the result against the
recorded patched SHA-256, so the script that runs is byte for byte the one the workflow was verified
with. Any mismatch stops with the file and both digests.
"""

from __future__ import annotations

import argparse
import hashlib
import re
from pathlib import Path

HUNK = re.compile(r"^@@ -(\d+)(?:,(\d+))? \+(\d+)(?:,(\d+))? @@")


def sha256(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def read_checksums(path: Path) -> dict[str, str]:
    """``upstream`` and ``patched`` digests from ``dvf.sha256``."""
    found = {}
    for line in path.read_text().splitlines():
        if line.strip():
            digest, name = line.split(None, 1)
            found[name.strip()] = digest
    return found


def apply_patch(original: str, patch: str) -> str:
    """Apply a unified diff; every context and removed line must match exactly."""
    lines = original.splitlines(keepends=True)
    output: list[str] = []
    position = 0
    hunks = patch.splitlines(keepends=True)
    index = 0
    while index < len(hunks):
        match = HUNK.match(hunks[index])
        index += 1
        if not match:
            continue
        start = int(match.group(1)) - 1 if int(match.group(2) or 1) else int(match.group(1))
        output += lines[position:start]
        position = start
        while index < len(hunks) and not HUNK.match(hunks[index]):
            line = hunks[index]
            index += 1
            if line.startswith("\\"):
                continue
            tag, text = line[:1], line[1:]
            if tag in (" ", "-"):
                if position >= len(lines) or lines[position] != text:
                    raise ValueError(f"patch does not apply at line {position + 1}: expected {text!r}")
                position += 1
                if tag == " ":
                    output.append(text)
            elif tag == "+":
                output.append(text)
    return "".join(output + lines[position:])


def prepare(upstream: Path, patch: Path, checksums: Path, output: Path) -> None:
    expected = read_checksums(checksums)
    data = upstream.read_bytes()
    if sha256(data) != expected["upstream"]:
        raise SystemExit(
            f"{upstream} is not the pinned upstream dvf.py (commit 6bc7895): SHA-256 {sha256(data)}, "
            f"expected {expected['upstream']}. Use dvf.py from that commit of "
            "github.com/secdio/DeepVirFinder_protocol (docs/usage/resource-acquisition.md#dvf_models)."
        )
    patched = apply_patch(data.decode(), patch.read_text()).encode()
    if sha256(patched) != expected["patched"]:
        raise SystemExit(f"patched dvf.py has SHA-256 {sha256(patched)}, expected {expected['patched']}")
    output.parent.mkdir(parents=True, exist_ok=True)
    if output.exists():
        output.chmod(0o644)
    output.write_bytes(patched)
    output.chmod(0o444)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--upstream", type=Path, required=True)
    parser.add_argument("--patch", type=Path, required=True)
    parser.add_argument("--checksums", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    prepare(args.upstream, args.patch, args.checksums, args.output)


if __name__ == "__main__":
    main()
