"""Import points: every place where ViroStack accepts a file produced outside the run.

An import point is declared once, by the module that reads it, in ``modules/NAME/module.yaml`` under
``imports:`` (keyed by the dotted parameter path, so the key is the field it binds), and for the shared
fields outside ``modules/`` (samples-table columns, ``inputs.*``) in the control-layer registry
``config/import-points.yaml``. Existing field names and behaviour are unchanged: a declaration describes
a field, it does not create one. ``docs/development/import-points.md`` is generated from these records
(``scripts/generate_import_points.py``) and ``tests/test_import_points.py`` fails when a configuration
field or samples column that names a path is not declared (decision T-D6).

A declaration:

    scope: sample | run           # sample: a samples-table column; run: one value for the run
    kind: fasta | table | directory | file
    contract: {key: ..., columns: [...], format: ...}   # at least one
    reader: PATH:SYMBOL           # the code that reads and checks it; SYMBOL occurs in PATH
    summary: one sentence         # optional
    many: true                    # optional: the field holds a list of such paths
    rows: {paths: [FIELD, ...], fields: [FIELD, ...]}  # optional: a list of mappings, paths in FIELDs
    stands_in_for: [MODULE, ...]  # optional: the modules whose product this replaces (completeness)
    needed_by: [MODULE, ...]      # registry only: who needs it when every stands_in_for module is off
    alternatives: [POINT, ...]    # optional: other points that supply the same product

A module point is needed by its own module. ``not_imports:`` (module.yaml) or the registry's
``not_imports`` name fields that look like paths but are not products (names, labels, paths inside a
database) with the reason.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Any

import yaml

REGISTRY = "config/import-points.yaml"
SCOPES = ("sample", "run")
KINDS = ("fasta", "table", "directory", "file")
CONTRACT_KEYS = ("key", "columns", "format")
DECLARATION_KEYS = {
    "scope",
    "kind",
    "contract",
    "reader",
    "summary",
    "many",
    "rows",
    "stands_in_for",
    "needed_by",
    "alternatives",
}
REQUIRED_KEYS = ("scope", "kind", "contract", "reader")


@dataclass(frozen=True)
class ImportPoint:
    name: str  # samples.COLUMN, inputs.FIELD or MODULE.PARAMETER.PATH
    owner: str  # "registry" or the module name
    scope: str
    kind: str
    binds: tuple[str, ...]  # ("samples", COLUMN), ("inputs", FIELD) or ("modules", MODULE, *PATH)
    contract: dict[str, Any]
    reader: str
    summary: str = ""
    many: bool = False
    rows: dict[str, tuple[str, ...]] | None = None
    stands_in_for: tuple[str, ...] = ()
    needed_by: tuple[str, ...] = ()
    alternatives: tuple[str, ...] = ()

    @property
    def field(self) -> str:
        """The configuration field (or samples column) as a user writes it."""
        if self.binds[0] == "modules":
            return "modules." + self.binds[1] + ".parameters." + ".".join(self.binds[2:])
        if self.binds[0] == "samples":
            return f"samples.tsv column {self.binds[1]}"
        return ".".join(self.binds)

    @property
    def module(self) -> str | None:
        return self.binds[1] if self.binds[0] == "modules" else None

    @property
    def parameter(self) -> tuple[str, ...]:
        return self.binds[2:] if self.binds[0] == "modules" else ()

    @property
    def consumers(self) -> tuple[str, ...]:
        return self.needed_by or ((self.module,) if self.module else ())


def _problem_list(name: str, data: Any, repo: Path, modules: set[str] | None, registry: bool) -> list[str]:
    """Problems of one declaration (empty when it is well formed)."""
    where = f"import point {name}"
    if not isinstance(data, dict):
        return [f"{where}: must be a mapping"]
    problems = []
    unknown = sorted(set(data) - DECLARATION_KEYS)
    if unknown:
        problems.append(f"{where}: unknown key {', '.join(unknown)}")
    problems += [f"{where}: needs {key}" for key in REQUIRED_KEYS if key not in data]
    if problems:
        return problems
    if data["scope"] not in SCOPES:
        problems.append(f"{where}: scope must be one of {', '.join(SCOPES)}")
    if data["kind"] not in KINDS:
        problems.append(f"{where}: kind must be one of {', '.join(KINDS)}")
    contract = data["contract"]
    if (
        not isinstance(contract, dict)
        or not contract
        or set(contract) - set(CONTRACT_KEYS)
        or not all(
            (isinstance(v, str) and v.strip())
            or (isinstance(v, list) and v and all(isinstance(i, str) and i for i in v))
            for v in contract.values()
        )
    ):
        problems.append(f"{where}: contract maps {', '.join(CONTRACT_KEYS)} to non-empty values")
    reader = data["reader"]
    path, _, symbol = str(reader).partition(":")
    if not path or not symbol:
        problems.append(f"{where}: reader is PATH:SYMBOL, not {reader!r}")
    elif not (Path(repo) / path).is_file():
        problems.append(f"{where}: reader file {path} does not exist")
    elif symbol not in (Path(repo) / path).read_text():
        problems.append(f"{where}: reader {symbol} does not occur in {path}")
    if "many" in data and type(data["many"]) is not bool:
        problems.append(f"{where}: many must be true or false")
    rows = data.get("rows")
    if rows is not None:
        if (
            not isinstance(rows, dict)
            or set(rows) - {"paths", "fields"}
            or not isinstance(rows.get("paths"), list)
            or not rows["paths"]
            or not all(isinstance(f, str) and f for f in [*rows["paths"], *rows.get("fields", [])])
        ):
            problems.append(f"{where}: rows has paths (a non-empty list of fields) and optional fields")
        if data.get("many"):
            problems.append(f"{where}: rows and many do not go together")
    for key in ("stands_in_for", "needed_by"):
        value = data.get(key, [])
        if not isinstance(value, list) or not all(isinstance(v, str) for v in value):
            problems.append(f"{where}: {key} must be a list of module names")
        elif modules is not None and set(value) - modules:
            problems.append(f"{where}: {key} names unknown modules {', '.join(sorted(set(value) - modules))}")
    if "needed_by" in data and not registry:
        problems.append(f"{where}: needed_by belongs to the registry; a module point is needed by its module")
    if "alternatives" in data and (
        not isinstance(data["alternatives"], list)
        or not all(isinstance(v, str) for v in data["alternatives"])
    ):
        problems.append(f"{where}: alternatives must be a list of import point names")
    return problems


def _point(name: str, owner: str, binds: tuple[str, ...], data: dict) -> ImportPoint:
    rows = data.get("rows")
    return ImportPoint(
        name=name,
        owner=owner,
        scope=data["scope"],
        kind=data["kind"],
        binds=binds,
        contract=dict(data["contract"]),
        reader=data["reader"],
        summary=str(data.get("summary", "")).strip(),
        many=bool(data.get("many", False)),
        rows=(
            {"paths": tuple(rows["paths"]), "fields": tuple(rows.get("fields", []))}
            if rows is not None
            else None
        ),
        stands_in_for=tuple(data.get("stands_in_for", [])),
        needed_by=tuple(data.get("needed_by", [])),
        alternatives=tuple(data.get("alternatives", [])),
    )


def template_leaves(data: Any, prefix: tuple[str, ...] = ()) -> dict[tuple[str, ...], Any]:
    """Dotted leaf paths of a parameter template: a non-empty mapping is descended into."""
    found: dict[tuple[str, ...], Any] = {}
    for key, value in (data or {}).items():
        if isinstance(value, dict) and value:
            found.update(template_leaves(value, (*prefix, str(key))))
        else:
            found[(*prefix, str(key))] = value
    return found


def module_template(repo: Path, module: str) -> dict:
    """The module's parameter template: config/modules/NAME.yaml or, for an added module, its config.yaml."""
    for path in (
        Path(repo) / "config/modules" / f"{module}.yaml",
        Path(repo) / "modules" / module / "config.yaml",
    ):
        if path.is_file():
            return yaml.safe_load(path.read_text()) or {}
    return {}


def module_declarations(repo: Path, module: str, manifest: dict, modules: set[str] | None = None):
    """(points, not_imports, problems) declared in one module.yaml."""
    points: list[ImportPoint] = []
    problems: list[str] = []
    declared = manifest.get("imports", {})
    excluded = manifest.get("not_imports", {})
    if not isinstance(declared, dict):
        return [], {}, ["module.yaml: imports must map parameter paths to declarations"]
    if not isinstance(excluded, dict) or not all(isinstance(v, str) and v.strip() for v in excluded.values()):
        return [], {}, ["module.yaml: not_imports must map parameter paths to a reason"]
    leaves = template_leaves(module_template(repo, module))
    for key, data in declared.items():
        name = f"{module}.{key}"
        parameter = tuple(str(key).split("."))
        if parameter not in leaves:
            problems.append(f"import point {name}: {key} is not a parameter of the {module} template")
        found = _problem_list(name, data, repo, modules, registry=False)
        if not found and data["scope"] != "run":
            found.append(f"import point {name}: a module parameter is one value for the run (scope run)")
        problems += found
        if not found:
            points.append(_point(name, module, ("modules", module, *parameter), data))
    for key in excluded:
        if tuple(str(key).split(".")) not in leaves:
            problems.append(f"not_imports {module}.{key}: not a parameter of the {module} template")
        if key in declared:
            problems.append(f"not_imports {module}.{key}: also declared under imports")
    return points, {f"{module}.{key}": reason for key, reason in excluded.items()}, problems


def registry_declarations(repo: Path, modules: set[str] | None = None):
    """(points, not_imports, problems) of the control-layer registry."""
    path = Path(repo) / REGISTRY
    data = yaml.safe_load(path.read_text()) or {}
    problems: list[str] = []
    unknown = sorted(set(data) - {"samples", "inputs", "not_imports"})
    if unknown:
        problems.append(f"{REGISTRY}: unknown section {', '.join(unknown)}")
    points = []
    for section, scope in (("samples", "sample"), ("inputs", "run")):
        for field, spec in (data.get(section) or {}).items():
            name = f"{section}.{field}"
            found = _problem_list(name, spec, repo, modules, registry=True)
            if not found and spec["scope"] != scope:
                found.append(f"import point {name}: scope must be {scope}")
            problems += found
            if not found:
                points.append(_point(name, "registry", (section, field), spec))
    excluded = data.get("not_imports") or {}
    if not isinstance(excluded, dict) or not all(isinstance(v, str) and v.strip() for v in excluded.values()):
        problems.append(f"{REGISTRY}: not_imports maps a field to the reason it is not an import point")
        excluded = {}
    return points, dict(excluded), problems


def load(repo: Path) -> tuple[dict[str, ImportPoint], dict[str, str], list[str]]:
    """Every import point of the checkout by name, the declared non-imports and all problems found."""
    from control.modules import describe, module_dirs

    repo = Path(repo)
    directories = module_dirs(repo)
    modules = {directory.name for directory in directories}
    points, excluded, problems = registry_declarations(repo, modules)
    for directory in directories:
        found, skipped, wrong = module_declarations(repo, directory.name, describe(directory), modules)
        points += found
        excluded.update(skipped)
        problems += [f"{directory.name}: {item}" for item in wrong]
    by_name: dict[str, ImportPoint] = {}
    for point in points:
        if point.name in by_name:
            problems.append(f"import point {point.name} is declared twice")
        by_name[point.name] = point
    for point in by_name.values():
        strange = [name for name in point.alternatives if name not in by_name]
        if strange:
            problems.append(
                f"import point {point.name}: alternatives are not import points: {', '.join(strange)}"
            )
    return by_name, excluded, problems


def points(repo: Path) -> dict[str, ImportPoint]:
    """The import points; a malformed declaration raises ValueError naming every problem."""
    found, _, problems = load(repo)
    if problems:
        raise ValueError("; ".join(problems))
    return found


def looks_like_path(value: Any) -> bool:
    """A template value that may name a file: unset (null), a list, or a text with / or a suffix."""
    if value is None or isinstance(value, list) or value == {}:
        return True
    return isinstance(value, str) and ("/" in value or "." in value.strip(".")) and " " not in value
