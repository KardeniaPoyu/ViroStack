#!/usr/bin/env python3
"""The rule text Snakemake reads: the rule files of the Snakefile's ``RULE_FILES``, in order, joined.

    python scripts/rule_text.py check                 # working tree against HEAD; exit 1 on a difference
    python scripts/rule_text.py check --against REV   # working tree against another commit

A built-in module that moves into ``modules/<name>/`` (work plan E3) must leave this text byte-identical:
the same rules, in the same bytes and the same order, only read from another file. That is stronger than
the plan fingerprint, which compares what the rules run, not their text. Each entry of ``RULE_FILES`` is
``workflow/rules/ENTRY.smk`` or ``modules/ENTRY/rules.smk``, as ``control.modules.rule_paths`` resolves
it; modules added as directories are included after these and are not part of the text.
"""

from __future__ import annotations

import argparse
import ast
import re
import subprocess
from collections.abc import Callable
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
ENTRIES = re.compile(r"^RULE_FILES = \((.*?)^\)", re.S | re.M)


def entries(snakefile: str) -> tuple[str, ...]:
    """The ``RULE_FILES`` tuple of a Snakefile's text."""
    found = ENTRIES.search(snakefile)
    if not found:
        raise ValueError("the Snakefile has no RULE_FILES tuple")
    return tuple(ast.literal_eval("(" + found.group(1) + ")"))


def rule_text(names: tuple[str, ...], exists: Callable[[str], bool], read: Callable[[str], str]) -> list:
    """(path, text) of each entry in order: ``workflow/rules/NAME.smk`` if it exists, else the module's."""
    found = []
    for name in names:
        shared, own = f"workflow/rules/{name}.smk", f"modules/{name}/rules.smk"
        path = shared if exists(shared) else own
        if not exists(path):
            raise ValueError(f"rule file {name} is neither {shared} nor {own}")
        found.append((path, read(path)))
    return found


def tree(repo: Path):
    return (lambda path: (repo / path).is_file()), (lambda path: (repo / path).read_text())


def commit(repo: Path, rev: str):
    def exists(path: str) -> bool:
        return subprocess.run(["git", "-C", str(repo), "cat-file", "-e", f"{rev}:{path}"]).returncode == 0

    def read(path: str) -> str:
        return subprocess.run(
            ["git", "-C", str(repo), "show", f"{rev}:{path}"], capture_output=True, text=True, check=True
        ).stdout

    return exists, read


def compare(old: list, new: list) -> list[str]:
    """Report lines: empty when the joined texts are byte-identical (moves are listed by ``moves``)."""
    before, after = "".join(text for _, text in old), "".join(text for _, text in new)
    if before == after:
        return []
    offset = next((i for i, (a, b) in enumerate(zip(before, after)) if a != b), min(len(before), len(after)))
    line = before[:offset].count("\n") + 1
    place, position = "", 0
    for path, text in new:
        if position + len(text) > offset:
            place = path
            break
        position += len(text)
    return [f"rule text differs from line {line} of the joined text (in {place or 'the end'})"]


def moves(old: list, new: list) -> list[str]:
    return [f"{a} -> {b}" for (a, _), (b, _) in zip(old, new) if a != b and len(old) == len(new)]


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("command", choices=["check"])
    parser.add_argument("--against", default="HEAD")
    args = parser.parse_args(argv)
    exists, read = commit(REPO, args.against)
    old = rule_text(entries(read("workflow/Snakefile")), exists, read)
    exists, read = tree(REPO)
    new = rule_text(entries(read("workflow/Snakefile")), exists, read)
    problems = compare(old, new)
    for line in problems:
        print(line)
    if not problems:
        moved = moves(old, new)
        print(
            f"rule text identical to {args.against} ({len(new)} files"
            + (f"; moved: {', '.join(moved)})" if moved else ")")
        )
    return 1 if problems else 0


if __name__ == "__main__":
    raise SystemExit(main())
