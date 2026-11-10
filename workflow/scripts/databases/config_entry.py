"""Write one registered resource into a project's databases.yaml without losing user content.

The edit is line based so comments and other entries survive. The result is re-parsed and compared
with the intended data; when a line edit cannot be proven correct, the whole file is rewritten and
the previous bytes are kept in a ``.bak`` copy. A repointed entry is also backed up.
"""

from __future__ import annotations

import json
import os
import re
import uuid
from pathlib import Path
from typing import Any

import yaml

FIELDS = ("path", "version", "manifest")
NAME_PATTERN = re.compile(r"[a-z][a-z0-9_-]*")
VALUE_WITH_COMMENT = re.compile(r"""^(?P<value>"[^"]*"|'[^']*'|[^#]*?)\s*(?P<comment>\s#.*)?$""")


class ConfigWriteError(ValueError):
    """The databases file cannot be updated safely."""


class _CannotEditInPlace(Exception):
    """Internal: the file shape needs a whole-file rewrite."""


def _same_path(existing: str, new: str, base: Path) -> bool:
    if existing == new:
        return True
    first = Path(existing)
    if not first.is_absolute():
        first = base / first
    return first.resolve() == Path(new).resolve()


def _scalar(value: str) -> str:
    return json.dumps(str(value), ensure_ascii=False)


def _block_end(lines: list[str], start: int) -> int:
    end = start + 1
    while end < len(lines):
        line = lines[end]
        if line.strip() and not line[0].isspace():
            break
        end += 1
    return end


def _field_line(indent: str, field: str, value: str, old_rest: str | None) -> str:
    comment = ""
    if old_rest is not None:
        match = VALUE_WITH_COMMENT.match(old_rest.rstrip("\n"))
        if match and match.group("comment"):
            comment = "  " + match.group("comment").strip()
    return f"{indent}{field}: {_scalar(value)}{comment}\n"


def _edit_block(lines: list[str], start: int, values: dict[str, str]) -> list[str]:
    end = _block_end(lines, start)
    body = lines[start + 1 : end]
    indent = "  "
    for line in body:
        if line.strip() and not line.lstrip().startswith("#"):
            indent = line[: len(line) - len(line.lstrip())]
            break
    last_content = -1
    pending = dict(values)
    for number, line in enumerate(body):
        stripped = line.strip()
        if stripped and not stripped.startswith("#"):
            last_content = number
        for field in list(pending):
            match = re.match(rf"^(\s+){field}\s*:(.*)$", line)
            if match:
                body[number] = _field_line(match.group(1), field, pending.pop(field), match.group(2))
    additions = [_field_line(indent, field, value, None) for field, value in pending.items()]
    body[last_content + 1 : last_content + 1] = additions
    return lines[: start + 1] + body + lines[end:]


def _edit_text(text: str, data: dict[str, Any], name: str, values: dict[str, str]) -> str:
    lines = text.splitlines(keepends=True)
    if lines and not lines[-1].endswith("\n"):
        lines[-1] += "\n"
    key = re.compile(rf"^{re.escape(name)}\s*:(?P<rest>.*)$")
    for number, line in enumerate(lines):
        match = key.match(line)
        if not match:
            continue
        rest = match.group("rest").split("#", 1)[0].strip()
        if rest:
            raise _CannotEditInPlace()
        return "".join(_edit_block(lines, number, values))
    if not data:
        lines = [line for line in lines if line.strip() != "{}"]
    block = [f"{name}:\n"] + [f"  {field}: {_scalar(values[field])}\n" for field in FIELDS if field in values]
    separator = ["\n"] if lines and lines[-1].strip() else []
    return "".join(lines + separator + block)


def _backup_path(target: Path) -> Path:
    candidate = target.with_name(target.name + ".bak")
    counter = 0
    while candidate.exists():
        counter += 1
        candidate = target.with_name(f"{target.name}.bak.{counter}")
    return candidate


def _atomic_write(target: Path, text: str) -> None:
    target.parent.mkdir(parents=True, exist_ok=True)
    temp = target.with_name(target.name + "." + uuid.uuid4().hex + ".tmp")
    temp.write_text(text)
    os.replace(temp, target)


def _load(text: str, target: Path) -> dict[str, Any]:
    try:
        data = yaml.safe_load(text) if text.strip() else {}
    except yaml.YAMLError as exc:
        raise ConfigWriteError(f"{target} is not valid YAML; fix it before registering: {exc}") from exc
    data = {} if data is None else data
    if not isinstance(data, dict):
        raise ConfigWriteError(f"{target} must be a mapping of resource ids")
    return data


def write_config_entry(
    databases_file: Path,
    name: str,
    values: dict[str, str],
    *,
    replace: bool = False,
    check_only: bool = False,
) -> dict[str, Any]:
    """Add or update ``name`` with path/version/manifest; returns what happened."""
    target = Path(databases_file).resolve()
    if not NAME_PATTERN.fullmatch(name):
        raise ConfigWriteError(f"Invalid resource id: {name}")
    unknown = sorted(set(values) - set(FIELDS))
    if unknown or not values.get("path"):
        raise ConfigWriteError("write-config needs a path and only path/version/manifest fields")
    text = target.read_text() if target.exists() else ""
    data = _load(text, target)
    existing = data.get(name)
    if existing is not None and not isinstance(existing, dict):
        raise ConfigWriteError(f"databases entry {name} in {target} is not a mapping; fix it by hand")
    existing = dict(existing or {})
    old_path = existing.get("path")
    repoints = bool(old_path) and not _same_path(str(old_path), values["path"], target.parent)
    if repoints and not replace:
        raise ConfigWriteError(
            f"{target} already points {name} at {old_path}, not {values['path']}; "
            "pass --replace to repoint it (the old file is kept as a .bak copy)"
        )
    entry = {**existing, **values}
    expected = {**data, name: entry}
    if check_only:
        return {"action": "checked", "file": str(target), "backup": None}
    if expected == data:
        return {"action": "unchanged", "file": str(target), "backup": None}
    backup = None
    try:
        new_text = _edit_text(text, data, name, values)
        if yaml.safe_load(new_text) != expected:
            raise _CannotEditInPlace()
        rewritten = False
    except (_CannotEditInPlace, yaml.YAMLError):
        new_text = yaml.safe_dump(expected, sort_keys=False)
        rewritten = True
    if text and (rewritten or repoints):
        backup = _backup_path(target)
        backup.write_text(text)
    _atomic_write(target, new_text)
    action = "updated" if name in data else "added"
    return {
        "action": action,
        "file": str(target),
        "backup": str(backup) if backup else None,
        "comments_preserved": not rewritten,
    }
