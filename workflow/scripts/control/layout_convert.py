"""Declarative converters of an import layout (decision T-D4): no code in layouts, a closed set of steps.

A binding (or a one-column sample product) of a schema-2 layout may name `convert:`, a list of steps,
each a mapping with one key:

    delimiter: ","                                   # tables: the source's delimiter (first step only)
    rename_columns: {OLD: NEW, ...}                  # tables
    select_columns: [COLUMN, ...]                    # tables: keep these, in this order
    rewrite_ids: {column: COLUMN, pattern: RE, replacement: TEXT}   # tables
    rewrite_ids: {pattern: RE, replacement: TEXT}    # FASTA: the header's first word

`pattern` must match a whole identifier (re.fullmatch); `replacement` may use the groups (\\1, \\g<name>)
and, for a sample product, {sample}. An identifier the pattern does not match, or two different
identifiers rewritten to one, is refused (IMP007). The converted product is written under the project
(control.layout_import); the source is only read.
"""

from __future__ import annotations

import csv
import io
import re
from pathlib import Path
from typing import Any, Callable

from control.config import ConfigError

STEPS = ("delimiter", "rename_columns", "select_columns", "rewrite_ids")
TABLE_STEPS = STEPS
FASTA_STEPS = ("rewrite_ids",)
SHOWN = 5


def parse(fail: Callable[[str, str], None], value: Any, where: str, kind: str, per_sample: bool) -> tuple:
    """The checked steps (IMP005 through `fail`); a tuple of one-key dicts as written."""
    allowed = {"table": TABLE_STEPS, "fasta": FASTA_STEPS}.get(kind)
    if allowed is None:
        fail(where, f"a {kind} cannot be converted; converters apply to tables and FASTA files")
    if not isinstance(value, list) or not value:
        fail(where, "must be a list of steps")
    steps = []
    for index, step in enumerate(value):
        at = f"{where}[{index}]"
        if not isinstance(step, dict) or len(step) != 1:
            fail(at, f"each step is a mapping with one of {', '.join(allowed)}")
        ((name, spec),) = step.items()
        if name not in allowed:
            fail(at, f"unknown step {name} (allowed for a {kind}: {', '.join(allowed)})")
        if name == "delimiter":
            if index != 0:
                fail(at, "delimiter is the first step: it says how the source is read")
            if not isinstance(spec, str) or len(spec) != 1 or spec in '\n\r"':
                fail(at, "delimiter is one character, for example ','")
        elif name == "rename_columns":
            if (
                not isinstance(spec, dict)
                or not spec
                or not all(isinstance(k, str) and k and isinstance(v, str) and v for k, v in spec.items())
            ):
                fail(at, "rename_columns maps old column names to new ones")
            if len(set(spec.values())) != len(spec):
                fail(at, "rename_columns gives two columns the same new name")
        elif name == "select_columns":
            if not isinstance(spec, list) or not spec or not all(isinstance(c, str) and c for c in spec):
                fail(at, "select_columns is a non-empty list of column names")
            if len(set(spec)) != len(spec):
                fail(at, "select_columns lists a column twice")
        else:
            keys = {"pattern", "replacement"} | ({"column"} if kind == "table" else set())
            if not isinstance(spec, dict) or set(spec) != keys:
                fail(at, f"rewrite_ids needs exactly {', '.join(sorted(keys))}")
            if not all(isinstance(v, str) and v for v in spec.values()):
                fail(at, "rewrite_ids values are non-empty texts")
            try:
                re.compile(spec["pattern"])
            except re.error as exc:
                fail(f"{at}.pattern", f"not a regular expression: {exc}")
            if "{sample}" in spec["replacement"] and not per_sample:
                fail(f"{at}.replacement", "{sample} is only known for a sample product")
        steps.append({name: spec})
    return tuple(steps)


def _rewriter(spec: dict, sample: str | None, source: Path) -> Callable[[str], str]:
    """A function old id -> new id that collects unmatched ids and refuses collisions at the end."""
    pattern = re.compile(spec["pattern"])
    replacement = spec["replacement"].replace("{sample}", sample or "")
    unmatched: list[str] = []
    mapped: dict[str, str] = {}
    origin: dict[str, str] = {}
    collisions: list[str] = []

    def rewrite(old: str) -> str:
        if old in mapped:
            return mapped[old]
        match = pattern.fullmatch(old)
        if not match:
            unmatched.append(old)
            mapped[old] = old
            return old
        new = match.expand(replacement)
        if new in origin and origin[new] != old:
            collisions.append(f"{origin[new]} and {old} -> {new}")
        origin.setdefault(new, old)
        mapped[old] = new
        return new

    def finish() -> None:
        if unmatched:
            raise ConfigError(
                f"{source}: rewrite_ids pattern {spec['pattern']!r} leaves {len(unmatched)} identifiers "
                f"unmatched: {', '.join(unmatched[:SHOWN])}; every identifier must match",
                code="IMP007",
            )
        if collisions:
            raise ConfigError(
                f"{source}: rewrite_ids maps different identifiers to one: {'; '.join(collisions[:SHOWN])}",
                code="IMP007",
            )

    rewrite.finish = finish  # type: ignore[attr-defined]
    return rewrite


def convert(path: Path, steps: tuple, kind: str, sample: str | None = None) -> bytes:
    """The converted content of `path` (IMP007 when a step cannot apply); the source is only read."""
    if kind == "fasta":
        return _convert_fasta(path, steps, sample)
    return _convert_table(path, steps, sample)


def _convert_fasta(path: Path, steps: tuple, sample: str | None) -> bytes:
    rewrites = [_rewriter(step["rewrite_ids"], sample, path) for step in steps]
    out = []
    with path.open() as handle:
        for line in handle:
            if line.startswith(">"):
                words = line[1:].rstrip("\r\n").split(maxsplit=1)
                name = words[0] if words else ""
                if not name:
                    raise ConfigError(f"{path}: a FASTA header without an identifier", code="IMP007")
                for rewrite in rewrites:
                    name = rewrite(name)
                line = ">" + name + (" " + words[1] if len(words) > 1 else "") + "\n"
            out.append(line)
    for rewrite in rewrites:
        rewrite.finish()
    return "".join(out).encode()


def _convert_table(path: Path, steps: tuple, sample: str | None) -> bytes:
    delimiter = "\t"
    if steps and "delimiter" in steps[0]:
        delimiter = steps[0]["delimiter"]
    with path.open(newline="") as handle:
        rows = list(csv.reader(handle, delimiter=delimiter))
    if not rows:
        raise ConfigError(f"{path}: an empty table has no header to convert", code="IMP007")
    header, body = rows[0], rows[1:]
    if len(set(header)) != len(header):
        raise ConfigError(f"{path}: the header names a column twice: {header}", code="IMP007")
    short = [index + 2 for index, row in enumerate(body) if row and len(row) != len(header)]
    if short:
        raise ConfigError(
            f"{path}: rows {', '.join(map(str, short[:SHOWN]))} do not have {len(header)} fields "
            f"(delimiter {delimiter!r})",
            code="IMP007",
        )
    body = [row for row in body if row]

    def need(columns, step):
        absent = [c for c in columns if c not in header]
        if absent:
            raise ConfigError(
                f"{path}: {step} names columns the table lacks: {', '.join(absent)} "
                f"(it has {', '.join(header)})",
                code="IMP007",
            )

    for step in steps:
        ((name, spec),) = step.items()
        if name == "rename_columns":
            need(spec, name)
            header = [spec.get(column, column) for column in header]
            if len(set(header)) != len(header):
                raise ConfigError(
                    f"{path}: rename_columns leaves two columns named alike: {header}", code="IMP007"
                )
        elif name == "select_columns":
            need(spec, name)
            indexes = [header.index(column) for column in spec]
            header = list(spec)
            body = [[row[i] for i in indexes] for row in body]
        elif name == "rewrite_ids":
            need([spec["column"]], name)
            index = header.index(spec["column"])
            rewrite = _rewriter(spec, sample, path)
            for row in body:
                row[index] = rewrite(row[index])
            rewrite.finish()
    out = io.StringIO()
    writer = csv.writer(out, delimiter="\t", lineterminator="\n")
    writer.writerow(header)
    writer.writerows(body)
    return out.getvalue().encode()
