"""Per-resource setup guidance for databases that a project still needs.

Used by ``pipeline.py check`` (and the errors of plan/run) so an assistant can copy the exact
commands for each missing database instead of searching the documentation. Nothing here runs
a command or touches the network; it only reads the registry, the docs headings and the
project's databases file.
"""

from __future__ import annotations

import re
from pathlib import Path
from typing import Any

import yaml

from databases import manage, tool_setup

MANAGER = "python workflow/scripts/databases/manage.py"
ACQUISITION = "docs/usage/resource-acquisition.md"
FALLBACK_DOC = "docs/usage/databases.md#existing-resources"
REF_ROOT = "REF_ROOT"
REQUIRED_MARKER = "path is required by a selected tool"
NAME_IN_ERROR = re.compile(r"databases\.([a-z][a-z0-9_-]*)\.path is required")
ACCESS_TEXT = {
    "automatic": "automatic recipe (the manager downloads and checks it)",
    "tool-setup": "tool setup (the tool downloads its own data)",
    "manual": "manual (obtain it yourself, then register it)",
}
# Extra guidance for resources whose licence the user must accept before acquisition.
LICENCE_NOTES = {
    "dvf_models": (
        "Source: models/ of https://github.com/secdio/DeepVirFinder_protocol at commit "
        "6bc7895b9f0cb99c352ffa234caefd04b299dc61; no other address or model format. "
        "Licence USC-RL v1.0 (academic or non-commercial only): the user confirms before any download "
        "and it is recorded in PLAN.md. Check workflow/scripts/vendor/deepvirfinder/models.sha256. "
        "Keep dvf.py of the same clone next to models/ (it is not bundled; the run checks and patches it). "
        "Not needed with deepvirfinder: false."
    ),
}


def _slug(heading: str) -> str:
    text = heading.strip().lower().replace(" ", "-")
    return re.sub(r"[^a-z0-9_-]", "", text)


def doc_anchor(repo: Path, name: str) -> str:
    """The most specific section of the acquisition guide that mentions the resource id."""
    path = Path(repo) / ACQUISITION
    if not path.is_file():
        return FALLBACK_DOC
    section = None
    in_body = None
    for line in path.read_text().splitlines():
        heading = re.match(r"^#{2,3} (.+)$", line)
        if heading:
            section = heading.group(1)
            if f"`{name}`" in section:
                return f"{ACQUISITION}#{_slug(section.replace('`', ''))}"
        elif (
            section
            and in_body is None
            and f"`{name}`" in line
            and ("|" in line or line.lstrip().startswith(f"- `{name}`"))
        ):
            in_body = section
    if in_body:
        return f"{ACQUISITION}#{_slug(in_body.replace('`', ''))}"
    return FALLBACK_DOC


def _flag(value: str) -> str:
    return f'"{value}"' if re.search(r"\s", value) else value


def _commands(
    name: str,
    route: str,
    spec: dict[str, Any],
    databases_file: Path,
    configured: str | None,
) -> list[str]:
    target = _flag(str(databases_file))
    root = f"--root {REF_ROOT}"
    if route == "automatic":
        return [
            f"{MANAGER} plan --resource {name} {root}",
            f"{MANAGER} fetch --resource {name} {root}",
            f"{MANAGER} build --resource {name} {root} --threads 1 --write-config {target}",
        ]
    if route == "tool-setup" and tool_setup.TOOL_SETUPS[name].supported:
        return [
            f"{MANAGER} tool-setup --resource {name} {root} --dry-run",
            f"{MANAGER} tool-setup --resource {name} {root} --threads 4 --write-config {target}",
        ]
    source = _flag(configured) if configured else f"/path/to/existing/{name}"
    pin = " --version LABEL" if str(spec.get("version")) == "user-supplied" else ""
    receipt = _flag(str(Path(databases_file).parent / "receipts" / f"{name}.json"))
    return [
        f"{MANAGER} register --resource {name} --source {source}{pin}"
        f" --receipt {receipt} --write-config {target}",
    ]


def _notes(name: str, route: str, spec: dict[str, Any]) -> list[str]:
    notes = [LICENCE_NOTES[name]] if name in LICENCE_NOTES else []
    if route == "tool-setup":
        setup = tool_setup.TOOL_SETUPS[name]
        notes.append(setup.summary)
        if setup.supported:
            notes.append("Needs Linux x86_64 and conda/mamba (pinned env in REF_ROOT/.tool-envs).")
            notes.append("Default --version label: <tool version>-setup<date> (upstream has none).")
        else:
            notes.append(setup.manual)
    if str(spec.get("version")) == "user-supplied":
        notes.append("Registry version is user-supplied: --version LABEL names the release you have.")
    if route == "automatic":
        notes.append("fetch/build download from the registry source: get the user's approval first.")
    return notes


def _access_text(name: str, route: str) -> str:
    if route == "tool-setup" and not tool_setup.TOOL_SETUPS[name].supported:
        return "tool setup, not yet scriptable here (manual steps; then register)"
    return ACCESS_TEXT[route]


def guidance_item(
    repo: Path,
    name: str,
    spec: dict[str, Any],
    databases_file: Path,
    configured: str | None,
    reason: str,
) -> dict[str, Any]:
    route = manage.resource_route(name, spec)
    return {
        "resource": name,
        "summary": spec.get("summary", ""),
        "reason": reason,
        "access": route,
        "access_text": _access_text(name, route),
        "commands": _commands(name, route, spec, databases_file, configured),
        "notes": _notes(name, route, spec),
        "docs": doc_anchor(repo, name),
        "databases_file": str(databases_file),
    }


def _read_entries(databases_file: Path) -> dict[str, dict[str, Any]]:
    if not databases_file.is_file():
        return {}
    data = yaml.safe_load(databases_file.read_text()) or {}
    if not isinstance(data, dict):
        return {}
    return {str(key): value for key, value in data.items() if isinstance(value, dict)}


def build_guidance(
    repo: Path,
    databases_file: Path | None,
    *,
    missing: dict[str, str] | None = None,
    error_text: str = "",
    scan_file: bool = True,
) -> list[dict[str, Any]]:
    """Guidance for blank entries, configured-but-absent paths and ids named in an error.

    ``scan_file=False`` limits it to ``missing`` (the requirements of a loaded workflow), so an
    entry for a switched-off tool is not reported.
    """
    if databases_file is None:
        return []
    registry = manage.load_registry(Path(repo) / "resources" / "databases" / "registry.yaml")
    entries = _read_entries(databases_file)
    wanted: dict[str, tuple[str, str | None]] = {}
    for name, entry in entries.items() if scan_file else []:
        if not entry.get("path"):
            wanted[name] = ("not set in databases.yaml (blank path)", None)
        elif not Path(str(entry["path"])).exists():
            wanted[name] = (f"path does not exist: {entry['path']}", str(entry["path"]))
    for name in NAME_IN_ERROR.findall(error_text):
        if name not in wanted:
            wanted[name] = ("no entry in databases.yaml", None)
    for name, path in (missing or {}).items():
        wanted[name] = (f"path does not exist: {path}", path)
    items = []
    for name, (reason, configured) in wanted.items():
        if name in registry:
            items.append(guidance_item(repo, name, registry[name], databases_file, configured, reason))
        else:
            items.append(unregistered_item(repo, name, databases_file, reason))
    return items


def unregistered_item(repo: Path, name: str, databases_file: Path, reason: str) -> dict[str, Any]:
    """A database a tool needs that the registry has no recipe for: say so instead of dropping it."""
    return {
        "resource": name,
        "summary": "no entry in the database registry",
        "reason": reason,
        "access": "manual",
        "access_text": "manual: prepare it as the guide says, then add path and version to databases.yaml",
        "commands": [],
        "notes": [],
        "docs": doc_anchor(repo, name),
        "databases_file": str(databases_file),
    }


def render_guidance(items: list[dict[str, Any]], repo: Path) -> list[str]:
    if not items:
        return []
    lines = [
        "",
        f"DATABASES: {len(items)} resource(s) still need setup. Run the commands from {repo}.",
        f"  {REF_ROOT} = a directory OUTSIDE this checkout with free disk (for example /data/references).",
        "  Ask the user before downloads or large builds. If a tool is switched off in the config, its",
        "  entry in databases.yaml is not needed.",
    ]
    for number, item in enumerate(items, start=1):
        lines.append("")
        lines.append(f"[{number}] {item['resource']}: {item['summary']}")
        lines.append(f"    status: {item['reason']}")
        lines.append(f"    access: {item['access_text']}")
        for note in item["notes"]:
            lines.append(f"    note:   {note}")
        for command in item["commands"]:
            lines.append(f"    $ {command}")
        lines.append(f"    docs:   {item['docs']}")
    lines.append("")
    lines.append("After the commands, rerun the same check; --write-config has filled databases.yaml.")
    return lines
