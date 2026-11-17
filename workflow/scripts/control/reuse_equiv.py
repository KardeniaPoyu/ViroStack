"""Conservative checks that a source-run product equals what the new run would compute.

Every function returns human-readable reasons; an empty list means "no difference found", which
is weaker than a proof: code outside the module map, Snakefile changes and module parameters that
name files are compared by path or not at all (see docs/usage/recovery.md). Where the module map
cannot read an environment, script or database name from the code, every candidate of that kind
is compared instead, so an unreadable name refuses reuse rather than skipping the comparison.
"""

from __future__ import annotations

import functools
import importlib.util
import re
import sys
from pathlib import Path

from control.config import Context
from control.identity import IdentityError, digest, file_hash, identify_path
from control.modules import environment_index, environment_path, is_environment_file
from control.reuse_source import Source
from control.snapshot import source_assets
from control.status import read_json

# Stands for "every database the source run recorded" when a module names one the map cannot read.
ANY_DATABASE = "*"

INPUT_HELPERS = {
    "catalog": "viral_catalog",
    "candidates": "viral_candidates",
    "mags": "mags",
    "proteins": "proteins",
}


@functools.lru_cache(maxsize=4)
def module_map(repo: str):
    """``scripts/module_map.py`` of the checkout ``repo``, loaded once."""
    path = Path(repo) / "scripts/module_map.py"
    spec = importlib.util.spec_from_file_location("module_map", path)
    module = importlib.util.module_from_spec(spec)
    sys.modules["module_map"] = module
    spec.loader.exec_module(module)
    return module


@functools.lru_cache(maxsize=4)
def module_entries(repo: str) -> dict:
    """Per-module rules, scripts, environments and databases, from scripts/module_map.py."""
    return module_map(repo).analyse()[0]


def global_reasons(source: Source, ctx: Context) -> list[str]:
    reasons = []
    old = source.effective
    if old.get("assay") != ctx.config["assay"]:
        reasons.append(f"assay differs (source {old.get('assay')}, new {ctx.config['assay']})")
    if old.get("project", {}).get("id") != ctx.config["project"]["id"]:
        reasons.append("project.id differs from the source run")
    recorded = set(source.scientific.get("source_assets", []))
    try:
        current = {digest(files) for files in source_assets(ctx).values()}
    except IdentityError as exc:
        return reasons + [f"external source assets cannot be verified: {exc}"]
    if not recorded <= current:
        reasons.append(
            "an external source-script directory used by the source run changed or is not "
            "configured in the new run"
        )
    return reasons


def settings_reasons(source: Source, ctx: Context, modules: list[str]) -> list[str]:
    reasons = []
    for name in modules:
        old = source.effective.get("modules", {}).get(name, {"enabled": False})
        new = ctx.config["modules"][name]
        if bool(old.get("enabled")) != bool(new["enabled"]):
            reasons.append(f"{name}: enabled differs (source {bool(old.get('enabled'))})")
        elif old.get("enabled") and old.get("parameters") != new["parameters"]:
            reasons.append(f"{name}: parameters differ from the source run")
    return reasons


def sample_reasons(source: Source, ctx: Context) -> list[str]:
    old = source.scientific.get("samples", {})
    if set(old) != set(ctx.sample_rows):
        return [f"sample set differs (source {sorted(old)}, new {sorted(ctx.sample_rows)})"]
    reasons = []
    for name, row in old.items():
        for key, value in row.items():
            current = ctx.sample_rows[name].get(key, "")
            if isinstance(value, dict) and "content_identity" in value:
                if not current or not Path(current).exists():
                    reasons.append(f"sample {name}: {key} is missing in the new table")
                elif identify_path(current)["content_identity"] != value["content_identity"]:
                    reasons.append(f"sample {name}: content of {key} differs from the source run")
            elif value != current:
                reasons.append(f"sample {name}: {key} differs from the source run")
    return reasons


def input_problem(key: str, old: dict, new: dict, recorded: dict) -> str | None:
    if key not in new:
        return f"inputs.{key} is missing in the new configuration"
    if key not in recorded:
        return None if old.get(key) == new[key] else f"inputs.{key} differs from the source run"
    if not Path(new[key]).exists():
        return f"inputs.{key} does not exist: {new[key]}"
    if identify_path(new[key])["content_identity"] != recorded[key]["content_identity"]:
        return f"content of inputs.{key} differs from the source run"
    return None


def input_reasons(source: Source, ctx: Context, helpers: set[str]) -> list[str]:
    """Inputs the source run used, plus inputs the modules read through a CTX helper."""
    recorded = source.scientific.get("input_roles", {})
    old = source.effective.get("inputs", {})
    relevant = {INPUT_HELPERS[name] for name in helpers if name in INPUT_HELPERS}
    reasons = []
    for key in sorted((set(old) | set(ctx.config["inputs"])) & (set(recorded) | relevant)):
        problem = input_problem(key, old, ctx.config["inputs"], recorded)
        if problem:
            reasons.append(problem)
    return reasons


def current_database(entry: dict) -> str | None:
    path = Path(entry["path"])
    if path.is_file():
        return identify_path(path)["content_identity"]
    manifest = read_json(entry["manifest"]) if entry.get("manifest") else None
    return manifest.get("content_identity") if manifest else None


def database_reasons(source: Source, ctx: Context, names: set[str]) -> list[str]:
    reasons = []
    recorded = source.scientific.get("databases", {})
    if ANY_DATABASE in names:
        names = set(recorded)
    for name in sorted(names):
        if name not in recorded:
            continue
        entry = ctx.databases.get(name)
        if entry is None:
            reasons.append(f"database {name} is not configured in the new run")
        elif str(entry.get("version")) != str(recorded[name]["version"]):
            reasons.append(f"database {name}: version differs from the source run")
        elif current_database(entry) != recorded[name]["content_identity"]:
            reasons.append(f"database {name}: content differs from the source run")
    return reasons


def environment_files(repo: Path, names: set[str]) -> set[str]:
    """Environment files and their pin files (the pins decide the installed packages), in
    ``workflow/envs`` or a module directory's ``envs/``."""
    repo = Path(repo)
    index = environment_index(repo)
    files = set()
    for name in names:
        path = environment_path(repo, name, index)
        files.add(str(path.relative_to(repo)))
        files.update(str(pin.relative_to(repo)) for pin in path.parent.glob(f"{name}.*.pin.txt"))
    return files


def environment_parts(relative: str) -> tuple[str, str] | None:
    """(directory, environment name) of an environment YAML or pin file path, else None."""
    if not is_environment_file(relative):
        return None
    directory, _, base = relative.rpartition("/")
    return directory, base.split(".", 1)[0]


def unresolved_kinds(entry) -> set[str]:
    return {
        item.split("(", 1)[0].removeprefix("CTX.") for item in entry.unresolved if item.startswith("CTX.")
    }


def code_files(
    repo: Path, modules: list[str], helpers_too: bool = True
) -> tuple[set[str], set[str], set[str]]:
    """Repository-relative code files, database names and CTX input helpers of the modules.

    Code files are the rule files, the scripts the rules name (``CTX.script`` or a literal path in a
    module directory), the local files those scripts import (transitively; ``helpers_too=False``
    leaves them out) and the environment and pin files.
    """
    repo = Path(repo)
    entries = module_entries(str(repo))
    files: set[str] = set()
    databases: set[str] = set()
    helpers: set[str] = set()
    envs: set[str] = set()
    for name in modules:
        entry = entries[name]
        unreadable = unresolved_kinds(entry)
        files.update(entry.rules)
        scripts = {f"workflow/scripts/{item}" for item in entry.scripts} | entry.local
        files.update(scripts)
        if helpers_too:
            files.update(module_map(str(repo)).repo_helper_closure(scripts))
        envs.update(entry.envs)
        databases.update(entry.dbs)
        helpers.update(entry.ctx_helpers)
        if "script" in unreadable:
            files.update(str(p.relative_to(repo)) for p in (repo / "workflow/scripts").rglob("*.py"))
        if "env" in unreadable:
            envs.update(environment_index(repo))
        if "db" in unreadable or "require_db" in unreadable:
            databases.add(ANY_DATABASE)
    files.update(environment_files(repo, envs))
    return files, databases, helpers


RULE_FILE = re.compile(r"(?:workflow/rules/[^/]+\.smk|modules/[^/]+/rules\.smk)\Z")


def is_rule_file(relative: str) -> bool:
    return bool(RULE_FILE.match(relative))


def rule_reasons(source: Source, repo: Path, modules: list[str]) -> list[str]:
    """Rule code of each module compared with the source run's release, block by block.

    A module's own blocks must have the same text, and every unowned block next to them (docstring,
    imports, shared code) on either side must exist unchanged on the other; blocks of other modules in
    the same file do not count, and neither does which file a block is in (``module_map.rule_code``).
    """
    if source.release_dir is None:
        return []  # code_reasons reports the missing release
    parse = module_map(str(repo))
    reasons = []
    for name in modules:
        old_own, old_beside, old_all = parse.rule_code(Path(source.release_dir), name)
        new_own, new_beside, new_all = parse.rule_code(Path(repo), name)
        if old_own != new_own:
            reasons.append(f"rules of {name} differ from the source run's release")
            continue
        missing = sorted((old_beside - new_all) | (new_beside - old_all))
        if missing:
            first = missing[0].splitlines()[0] if missing[0] else "(empty)"
            reasons.append(
                f"shared rule code next to the rules of {name} differs from the source run's release: {first}"
            )
    return reasons


def code_reasons(source: Source, repo: Path, files: set[str], moved: list | None = None) -> list[str]:
    """Code files that differ from the source run's release. A file that only moved (not recorded at
    its path, same content as a recorded file whose path is gone here) is unchanged; ``moved`` collects
    those as (old path, new path)."""
    if source.release_dir is None:
        return ["the source run's code release is not available here; its code cannot be compared"]
    recorded = (read_json(source.release_dir / "release.json") or {}).get("files", {})
    gone: dict[str, list[str]] = {}
    for relative, sha in sorted(recorded.items()):
        if not (Path(repo) / relative).exists():
            gone[sha] = [*gone.get(sha, []), relative]
    # A pin file the source release had for one of these environments but this release lacks.
    envs = {environment_parts(item) for item in files if item.endswith(".yaml")} - {None}
    files = set(files) | {
        relative
        for relative in recorded
        if relative.endswith(".pin.txt") and environment_parts(relative) in envs
    }
    changed = []
    for relative in sorted(files):
        path = Path(repo) / relative
        sha = file_hash(path) if path.is_file() else None
        if sha is not None and recorded.get(relative) == sha:
            continue
        if sha is not None and relative not in recorded and gone.get(sha):
            if moved is not None:
                moved.append((gone[sha].pop(0), relative))
            else:
                gone[sha].pop(0)
            continue
        changed.append(relative)
    if not changed:
        return []
    shown = ", ".join(changed[:5]) + (f" and {len(changed) - 5} more" if len(changed) > 5 else "")
    return [f"code differs from the source run's release {source.release_id}: {shown}"]
