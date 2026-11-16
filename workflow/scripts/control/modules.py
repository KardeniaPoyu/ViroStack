"""Modules added as directories (``modules/<name>/``), discovered without editing core code.

A discovered module is one directory:

    modules/<name>/
      module.yaml   name, stage (one of config/stages.yaml), summary, methods (one sentence for the
                    methods draft), evidence: {level, record, next_gate}
      config.yaml   parameter template (the module's defaults; a project overrides keys of it)
      envs/         optional: the module's own Conda environments (``NAME.yaml`` with its
                    ``NAME.PLATFORM.pin.txt``), used as ``CTX.env("NAME")`` like the shared ones in
                    ``workflow/envs``; an environment name is unique across the repository
      rules.smk     rules inside `if CTX.enabled("<name>"):`, included like the built-in rule files,
                    so they use CTX; scripts may live in the module directory. Every rule has a log,
                    a benchmark and a pinned environment; every output is wrapped in ``ensure()``
                    (``directory()`` outputs are exempt), so Snakemake itself refuses an empty or wrong
                    product; output, log and benchmark paths come from ``CTX.result``, ``CTX.work`` and
                    ``CTX.log``, the same single place the built-in rules use (Snakemake ``pathvars``
                    would be a second one)
      skill.md      what an assistant needs to know to use the module

and, optionally:

      claims.yaml     what the module's products may and may not be taken to mean (format of
                      ``config/claims/*.yaml``; claim ids start with ``<name>.``), read by ``claims``
                      and ``audit`` with the shared ones
      databases.yaml  preparation recipes (format of ``resources/databases/registry.yaml``, with the
                      existing builders), joined to the shipped registry; a resource name is unique
      smoke.yaml      smoke-test commands for the module's own environments (format of
                      ``workflow/envs/smoke.yaml``)
      tests/          pytest files named ``test_<name>*.py``, collected by ``pytest`` with ``tests/``

The core reads the list from here: ``control.config.MODULES`` is the built-in modules followed by the
discovered ones, defaults come from ``config.yaml``, the stage from ``module.yaml``, the Snakefile includes
``rules.smk``, frozen releases contain ``modules/``. ``check_module`` is the conformance check
(``scripts/module_conformance.py``, run by ``scripts/check.py``). This module imports only the standard
library and PyYAML, because ``control.config`` uses it at import time.
"""

from __future__ import annotations

import re
from pathlib import Path

import yaml

NAME = re.compile(r"[a-z][a-z0-9_]*\Z")
REQUIRED_FILES = ("module.yaml", "config.yaml", "rules.smk", "skill.md")
RULE = re.compile(r"^(\s*)(?:rule|checkpoint)\s+(\w+)\s*:", re.M)
ENV = re.compile(r"""CTX\.env\(\s*['"]([^'"]+)['"]\s*\)""")
PATH_HELPERS = ("CTX.result(", "CTX.work(", "CTX.log(")
SHARED_ENVS = "workflow/envs"
SHIPPED_REGISTRY = "resources/databases/registry.yaml"
# Files in workflow/envs that are not rule environments; a module may not use these names.
RESERVED_ENVS = ("controller", "smoke")
ENVIRONMENT_FILE = re.compile(r"(?:workflow/envs|modules/[^/]+/envs)/[^/]+\Z")


def module_dirs(repo: Path) -> list[Path]:
    root = Path(repo) / "modules"
    if not root.is_dir():
        return []
    return sorted(path for path in root.iterdir() if path.is_dir() and (path / "module.yaml").is_file())


def describe(directory: Path) -> dict:
    data = yaml.safe_load((directory / "module.yaml").read_text()) or {}
    return {**data, "dir": directory}


def discover(repo: Path, builtin: tuple[str, ...] = ()) -> list[dict]:
    """Discovered modules in name order; a malformed directory raises with its path."""
    found = []
    for directory in module_dirs(repo):
        module = describe(directory)
        name = module.get("name")
        if name != directory.name or not NAME.match(str(name)):
            raise ValueError(f"{directory}/module.yaml: name must equal the directory name and be snake_case")
        if name in builtin:
            raise ValueError(f"{directory}: {name} is a built-in module name")
        found.append(module)
    return found


def module_files(repo: Path, relative: str) -> list[Path]:
    """``modules/<name>/<relative>`` of every discovered module that has it, in name order."""
    return [directory / relative for directory in module_dirs(repo) if (directory / relative).is_file()]


def claim_files(repo: Path) -> list[Path]:
    """Claim files: ``config/claims/*.yaml``, then each discovered module's ``claims.yaml``."""
    return sorted((Path(repo) / "config/claims").glob("*.yaml")) + module_files(repo, "claims.yaml")


def environment_dirs(repo: Path) -> list[Path]:
    """Where environments live: ``workflow/envs`` and every discovered module's ``envs/``."""
    repo = Path(repo)
    found = [repo / SHARED_ENVS]
    found += [directory / "envs" for directory in module_dirs(repo) if (directory / "envs").is_dir()]
    return found


def environment_index(repo: Path) -> dict[str, Path]:
    """Environment name -> its YAML file, across the repository; a name defined twice raises."""
    index: dict[str, Path] = {}
    for directory in environment_dirs(repo):
        for path in sorted(directory.glob("*.yaml")):
            if path.stem in RESERVED_ENVS and directory != Path(repo) / SHARED_ENVS:
                raise ValueError(f"{path}: {path.stem} is a reserved name in {SHARED_ENVS}")
            if path.stem in index:
                raise ValueError(
                    f"environment {path.stem} is defined twice: {index[path.stem]} and {path}; "
                    "environment names are unique across the repository"
                )
            index[path.stem] = path
    return index


def environment_path(repo: Path, name: str, index: dict[str, Path] | None = None) -> Path:
    """YAML file of environment ``name``; an unknown name gives its place in ``workflow/envs``."""
    index = environment_index(repo) if index is None else index
    return index.get(name, Path(repo) / SHARED_ENVS / f"{name}.yaml")


def is_environment_file(relative: str) -> bool:
    """A repository-relative path of an environment YAML or pin file (shared or a module's)."""
    return bool(ENVIRONMENT_FILE.match(relative))


def rule_bodies(text: str) -> list[tuple[str, str]]:
    """(rule name, body text) for every rule in a rules file."""
    matches = list(RULE.finditer(text))
    bodies = []
    for index, match in enumerate(matches):
        indent = len(match.group(1))
        lines = []
        for line in text[match.end() :].splitlines()[1:]:
            if line.strip() and len(line) - len(line.lstrip()) <= indent:
                break
            lines.append(line)
        bodies.append((match.group(2), "\n".join(lines)))
    return bodies


def directive_entries(body: str, directive: str) -> list[str]:
    """Entries of one directive in a rule body: its inline value, or one per line at the entries' indent."""
    lines = body.splitlines()
    for index, line in enumerate(lines):
        match = re.match(rf"^(\s*){directive}:\s*(.*)$", line)
        if not match:
            continue
        indent, inline = len(match.group(1)), match.group(2).strip()
        if inline:
            return [inline]
        block = []
        for following in lines[index + 1 :]:
            if following.strip() and len(following) - len(following.lstrip()) <= indent:
                break
            if following.strip():
                block.append(following)
        if not block:
            return []
        entry_indent = min(len(item) - len(item.lstrip()) for item in block)
        entries: list[str] = []
        for item in block:
            if len(item) - len(item.lstrip()) == entry_indent:
                entries.append(item.strip())
            else:
                entries[-1] += " " + item.strip()
        return entries
    return []


def check_module(directory: Path, repo: Path, stages: list[str]) -> list[str]:
    """Problems that keep a module directory from conforming; empty when it conforms."""
    directory, repo = Path(directory), Path(repo)
    problems = [f"missing {name}" for name in REQUIRED_FILES if not (directory / name).is_file()]
    if problems:
        return problems
    module = describe(directory)
    name = directory.name
    if module.get("name") != name:
        problems.append("module.yaml: name differs from the directory name")
    if module.get("stage") not in stages:
        problems.append(f"module.yaml: stage must be one of {stages}")
    for key in ("summary", "methods"):
        if not str(module.get(key) or "").strip():
            problems.append(f"module.yaml: {key} is empty")
    evidence = module.get("evidence") or {}
    if not str(evidence.get("level") or "").strip():
        problems.append("module.yaml: evidence.level is missing (the evidence record)")
    try:
        environments = environment_index(repo)
    except ValueError as exc:
        problems.append(str(exc))
        environments = {}
    if not isinstance(yaml.safe_load((directory / "config.yaml").read_text()) or {}, dict):
        problems.append("config.yaml: must be a mapping of parameters")
    text = (directory / "rules.smk").read_text()
    if not re.search(rf"""^if CTX\.enabled\(\s*['"]{name}['"]\s*\)\s*:""", text, re.M):
        problems.append(f'rules.smk: rules must sit under `if CTX.enabled("{name}"):`')
    bodies = rule_bodies(text)
    if not bodies:
        problems.append("rules.smk: no rule")
    for rule, body in bodies:
        for directive in ("log", "benchmark", "conda"):
            if not re.search(rf"^\s*{directive}:", body, re.M):
                problems.append(f"rule {rule}: no {directive}:")
        outputs = directive_entries(body, "output")
        for entry in outputs:
            if "ensure(" not in entry and "directory(" not in entry:
                problems.append(f"rule {rule}: output not wrapped in ensure(): {entry}")
        for directive in ("output", "log", "benchmark"):
            for entry in outputs if directive == "output" else directive_entries(body, directive):
                if not any(helper in entry for helper in PATH_HELPERS):
                    problems.append(
                        f"rule {rule}: {directive} path not from CTX.result/CTX.work/CTX.log: {entry}"
                    )
        for env in ENV.findall(body):
            yaml_file = environment_path(repo, env, environments)
            if not yaml_file.is_file():
                problems.append(f"rule {rule}: environment {env} does not exist")
            elif not list(yaml_file.parent.glob(f"{env}.*.pin.txt")):
                problems.append(f"rule {rule}: environment {env} has no pin file")
    if not (directory / "skill.md").read_text().strip():
        problems.append("skill.md is empty")
    problems += optional_file_problems(directory, repo, environments)
    return problems


def optional_file_problems(directory: Path, repo: Path, environments: dict[str, Path]) -> list[str]:
    """Problems of the optional files: claims.yaml, databases.yaml, smoke.yaml, tests/."""
    name, problems = directory.name, []
    claims = directory / "claims.yaml"
    if claims.is_file():
        data = yaml.safe_load(claims.read_text()) or {}
        items = data.get("claims") if isinstance(data, dict) else None
        if not isinstance(items, list) or not items:
            problems.append("claims.yaml: needs a nonempty claims list")
        else:
            for item in items:
                if not isinstance(item, dict) or not all(
                    str(item.get(k) or "").strip() for k in ("id", "may", "may_not")
                ):
                    problems.append("claims.yaml: every claim needs id, may and may_not")
                elif not str(item["id"]).startswith(f"{name}."):
                    problems.append(f"claims.yaml: claim id {item['id']} must start with {name}.")
    smoke = directory / "smoke.yaml"
    if smoke.is_file():
        data = yaml.safe_load(smoke.read_text()) or {}
        own = {path.stem for path in (directory / "envs").glob("*.yaml")}
        if not isinstance(data, dict) or not all(
            isinstance(commands, list) and commands and all(isinstance(c, str) for c in commands)
            for commands in data.values()
        ):
            problems.append("smoke.yaml: must map environment names to nonempty command lists")
        else:
            problems += [
                f"smoke.yaml: {env} is not an environment in envs/" for env in sorted(set(data) - own)
            ]
    tests = directory / "tests"
    if tests.is_dir():
        problems += [
            f"tests/{path.name}: test files are named test_{name}*.py (pytest needs unique names)"
            for path in sorted(tests.glob("test_*.py"))
            if not path.name.startswith(f"test_{name}")
        ]
    if (directory / "databases.yaml").is_file():
        try:
            from databases.manage import ResourceError, load_registry  # only the check needs it
        except ImportError as exc:  # pragma: no cover - workflow/scripts not on sys.path
            problems.append(f"databases.yaml: cannot load the registry code ({exc})")
        else:
            try:
                load_registry(Path(repo) / SHIPPED_REGISTRY)
            except (ResourceError, ValueError) as exc:
                problems.append(f"databases.yaml: {exc}")
    return problems
