#!/usr/bin/env python3
"""Generate docs/development/module-map.md: module name -> every file that implements it.

Everything is derived from the repository text, nothing is hand-listed:

* A *chunk* is one top-level (indent 0) statement of a ``.smk`` file with its indented body.
  A chunk whose ``if`` header names exactly one ``CTX.enabled('<module>')`` is owned by that
  module; every ``rule`` inside it belongs to the module. Other chunks holding rules are
  "shared rules"; the guard modules named in their header (directly, through a tuple or
  variable assigned in the same file) are cross-referenced.
* Inside a chunk, literal arguments of ``CTX.script`` / ``CTX.env`` / ``CTX.db`` /
  ``CTX.require_db`` / ``CTX.result`` are collected. Module-level ``NAME = ...CTX.script('x')``
  assignments of the same file count when the chunk mentions ``NAME``.
* Scripts additionally pull in local helpers found by parsing their ``import`` statements
  (``ast``), searched in the script's directory, directories it adds to ``sys.path`` and
  ``workflow/scripts``. Helpers are transitive.
* Tests are matched by grep: the quoted module name, its config template, or a script path
  (``dir/file.py``, a quoted ``'dir'/'file.py'`` pair, or a repository-unique file stem).

Anything that cannot be resolved from literals is listed under "Not statically resolved"
instead of being guessed.
"""

from __future__ import annotations

import ast
import re
import sys
from dataclasses import dataclass, field
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "workflow/scripts"))
from control.config import MODULES  # noqa: E402

TARGET = REPO / "docs/development/module-map.md"
SCRIPTS = REPO / "workflow/scripts"
LITERAL = r"""(['"])([^'"{}\n]+)\1"""
ENABLED = re.compile(r"""enabled\(\s*['"](\w+)['"]\s*\)""")
KNOWN_CTX = {"enabled", "module", "script", "env", "db", "require_db", "result", "work", "log", "data_path"}
SECTION = re.compile(r"^(\s*)(input|output|params|log|conda|shell|run|resources|threads|benchmark):")


@dataclass
class Chunk:
    file: str
    header: str
    lines: list[str]

    @property
    def text(self) -> str:
        return "\n".join(self.lines)


@dataclass
class Entry:
    """Everything found for one module, or for one shared chunk."""

    rules: dict[str, list[str]] = field(default_factory=dict)
    scripts: set[str] = field(default_factory=set)
    envs: set[str] = field(default_factory=set)
    dbs: set[str] = field(default_factory=set)
    results: set[str] = field(default_factory=set)
    foreign: set[str] = field(default_factory=set)
    helpers: set[str] = field(default_factory=set)
    ctx_helpers: set[str] = field(default_factory=set)
    unresolved: set[str] = field(default_factory=set)
    shared_gated: list[str] = field(default_factory=list)


def rule_files() -> list[Path]:
    paths = sorted((REPO / "workflow/rules").glob("*.smk"))
    extra = [REPO / "workflow/Snakefile", REPO / "workflow/DatabaseSnakefile"]
    return paths + [p for p in extra if p.is_file()]


def split_chunks(path: Path) -> tuple[list[Chunk], dict[str, str]]:
    """Return top-level chunks and ``NAME = ...`` assignment texts of one rule file."""
    chunks: list[Chunk] = []
    current: Chunk | None = None
    relative = str(path.relative_to(REPO))
    for line in path.read_text().splitlines():
        top = bool(line.strip()) and not line[0].isspace() and not line.startswith(("#", ")", "]", "}"))
        continuation = top and re.match(r"(elif|else)\b", line) is not None
        if top and not continuation:
            current = Chunk(relative, line, [line])
            chunks.append(current)
        elif current is not None:
            current.lines.append(line)
    assigned = {}
    for chunk in chunks:
        match = re.match(r"([A-Za-z_]\w*)\s*=", chunk.header)
        if match:
            assigned[match.group(1)] = chunk.text
    return chunks, assigned


def header_guards(chunk: Chunk, assigned: dict[str, str]) -> tuple[str | None, list[str]]:
    """Owner module (single positive literal guard) and every module the guard mentions."""
    if not re.match(r"if\b", chunk.header):
        return None, []
    named = ENABLED.findall(chunk.header)
    negated = "not CTX.enabled" in chunk.header or " or " in chunk.header or "any(" in chunk.header
    mentioned = list(named)
    for word in set(re.findall(r"[A-Za-z_]\w*", chunk.header)):
        if word in assigned and not assigned[word].startswith(chunk.header):
            body = assigned[word]
            mentioned += ENABLED.findall(body)
            mentioned += [m for m in re.findall(r"""['"](\w+)['"]""", body) if m in MODULES]
    mentioned = sorted(set(mentioned) & set(MODULES))
    if len(set(named)) == 1 and not negated:
        return named[0], mentioned
    return None, mentioned


def rules_in(chunk: Chunk) -> list[tuple[str, list[str]]]:
    """``(rule name, body lines)`` for every rule/checkpoint, at any indentation."""
    found = []
    lines = chunk.lines
    for index, line in enumerate(lines):
        match = re.match(r"(\s*)(?:rule|checkpoint)\s+(\w+)\s*:", line)
        if not match:
            continue
        indent = len(match.group(1))
        body = []
        for follow in lines[index + 1 :]:
            if follow.strip() and len(follow) - len(follow.lstrip()) <= indent:
                break
            body.append(follow)
        found.append((match.group(2), body))
    return found


def collect_refs(text: str, owner: str | None, entry: Entry) -> None:
    for _, name in re.findall(r"CTX\.script\(\s*" + LITERAL + r"\s*\)", text):
        entry.scripts.add(name)
    for _, name in re.findall(r"CTX\.env\(\s*" + LITERAL + r"\s*\)", text):
        entry.envs.add(name)
    for _, name in re.findall(r"CTX\.(?:db|require_db)\(\s*" + LITERAL + r"\s*\)", text):
        entry.dbs.add(name)
    for kind, pattern in (("script", LITERAL), ("env", LITERAL), ("db", LITERAL)):
        method = "(?:db|require_db)" if kind == "db" else kind
        for call in re.findall(r"CTX\." + method + r"\(\s*([^)]*)\)", text):
            if not re.fullmatch(r"\s*" + pattern + r"\s*", call):
                entry.unresolved.add(f"CTX.{kind}({call.strip()})")
    for module, rest in re.findall(r"""CTX\.result\(\s*['"](\w+)['"]\s*((?:,[^)]*)?)\)""", text):
        first = re.match(r"""\s*,\s*['"]([^'"]*)['"]""", rest)
        if not first:
            entry.unresolved.add(f"CTX.result('{module}', <non-literal first path part>, ...)")
            continue
        label = first.group(1)
        (entry.results if module == owner else entry.foreign).add(
            label if module == owner else f"{module}/{label}"
        )
    for name in re.findall(r"CTX\.(\w+)\(", text):
        if name not in KNOWN_CTX:
            entry.ctx_helpers.add(name)
    for directory in re.findall(r"workflow/scripts/([\w/]+)(?![\w/.])", text):
        if (SCRIPTS / directory).is_dir():
            for module in re.findall(r"^\s*(?:from|import)\s+(\w+)", text, flags=re.M):
                if (SCRIPTS / directory / f"{module}.py").is_file():
                    entry.scripts.add(f"{directory}/{module}.py")


def file_scripts(assigned: dict[str, str], text: str) -> set[str]:
    """Scripts bound to module-level names (``EXT_SCRIPT = CTX.script(...)``) used in ``text``."""
    found: set[str] = set()
    for name, body in assigned.items():
        if re.search(r"\b" + re.escape(name) + r"\b", text) and "CTX.script(" in body:
            found.update(n for _, n in re.findall(r"CTX\.script\(\s*" + LITERAL + r"\s*\)", body))
    return found


def add_chunk(entry: Entry, chunk: Chunk, assigned: dict[str, str], owner: str | None) -> None:
    names = [name for name, _ in rules_in(chunk)]
    if not names:
        return
    entry.rules[chunk.file] = [*entry.rules.get(chunk.file, []), *names]
    collect_refs(chunk.text, owner, entry)
    entry.scripts |= file_scripts(assigned, chunk.text)


def import_targets(path: Path) -> set[Path]:
    """Local ``workflow/scripts`` files imported by one script (best effort, see module doc)."""
    source = path.read_text()
    try:
        tree = ast.parse(source)
    except SyntaxError:
        return set()
    roots = [path.parent, SCRIPTS]
    roots += [path.parent.parent / d for d in re.findall(r"parents\[1\]\s*/\s*['\"](\w+)['\"]", source)]
    names: list[str] = []
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            names += [alias.name for alias in node.names]
        elif isinstance(node, ast.ImportFrom) and node.module and node.level == 0:
            names.append(node.module)
            names += [f"{node.module}.{alias.name}" for alias in node.names]
    found = set()
    for name in names:
        parts = name.split(".")
        for root in roots:
            for candidate in (root.joinpath(*parts).with_suffix(".py"), root.joinpath(*parts, "__init__.py")):
                if candidate.is_file() and SCRIPTS in candidate.parents and candidate != path:
                    found.add(candidate)
    return found


def helper_closure(scripts: set[str]) -> set[str]:
    seen: set[Path] = {SCRIPTS / s for s in scripts if (SCRIPTS / s).is_file()}
    frontier = list(seen)
    while frontier:
        for target in import_targets(frontier.pop()):
            if target not in seen:
                seen.add(target)
                frontier.append(target)
    return {str(p.relative_to(SCRIPTS)) for p in seen} - scripts


def test_hits(
    tests: dict[str, str], module: str | None, files: set[str], config_path: str | None, rules: set[str]
) -> tuple[list[str], list[str]]:
    """Return (tests tied to scripts/template/rules, tests that only quote the module name)."""
    stems: dict[str, int] = {}
    for path in SCRIPTS.rglob("*.py"):
        stems[path.stem] = stems.get(path.stem, 0) + 1
    strong: list[str] = []
    weak: list[str] = []
    for name, text in tests.items():
        named = bool(module) and (re.search(rf"""['"]{re.escape(module)}['"]""", text) is not None)
        found = bool(config_path and config_path in text)
        found = found or any(re.search(rf"\b{re.escape(rule)}\b", text) for rule in rules - {"all"})
        for rel in files:
            directory, _, base = rel.rpartition("/")
            stem = Path(base).stem
            quoted = rf"""['"]{re.escape(directory)}['"]\s*/\s*['"]{re.escape(base)}['"]"""
            pair = quoted if directory else None
            unique = stems.get(stem, 0) == 1 and stem not in {"__init__"}
            words = rf"(?:import|from)\s+(?:\w+\.)*{re.escape(stem)}\b|\b{re.escape(stem)}\.py\b"
            found = found or rel in text or bool(pair and re.search(pair, text))
            found = found or bool(unique and re.search(words, text))
        if found:
            strong.append(name)
        elif named:
            weak.append(name)
    return sorted(strong), sorted(weak)


def config_templates() -> dict[str, str]:
    import yaml

    modules = yaml.safe_load((REPO / "config/config.yaml").read_text())["modules"]
    return {name: f"config/{modules[name]['config']}" for name in MODULES}


def analyse() -> tuple[dict[str, Entry], list[tuple[Chunk, Entry, list[str]]], dict[str, Entry]]:
    """Per-module entries, shared chunks (chunk, entry, guard modules) and files per module."""
    modules = {name: Entry() for name in MODULES}
    shared: list[tuple[Chunk, Entry, list[str]]] = []
    for path in rule_files():
        chunks, assigned = split_chunks(path)
        for chunk in chunks:
            owner, mentioned = header_guards(chunk, assigned)
            if owner in modules:
                add_chunk(modules[owner], chunk, assigned, owner)
            elif rules_in(chunk):
                entry = Entry()
                add_chunk(entry, chunk, assigned, None)
                shared.append((chunk, entry, mentioned))
                for name in mentioned:
                    names = ", ".join(n for n, _ in rules_in(chunk))
                    modules[name].shared_gated.append(f"{chunk.file}: {names}")
    return modules, shared, modules


def code(items) -> str:
    return ", ".join(f"`{item}`" for item in sorted(items)) or "none"


def rule_text(rules: dict[str, list[str]]) -> str:
    return "; ".join(f"`{file}`: {code(names)}" for file, names in sorted(rules.items())) or "none found"


def render_entry(
    entry: Entry, tests: tuple[list[str], list[str]], helpers_label: str = "helpers"
) -> list[str]:
    lines = [f"- rules: {rule_text(entry.rules)}"]
    lines.append(f"- scripts: {code('workflow/scripts/' + s for s in entry.scripts)}")
    if entry.helpers:
        lines.append(f"- {helpers_label} (imported): {code('workflow/scripts/' + s for s in entry.helpers)}")
    lines.append(f"- environments: {code('workflow/envs/' + e + '.yaml' for e in entry.envs)}")
    lines.append(f"- databases: {code(entry.dbs)}")
    lines.append(f"- results: {code('results/' + r for r in entry.results)}")
    if entry.foreign:
        lines.append(f"- reads results of other modules: {code(entry.foreign)}")
    if entry.ctx_helpers:
        lines.append(
            f"- inputs via `CTX` helpers (defined in `workflow/scripts/control/config.py`): "
            f"{code(entry.ctx_helpers)}"
        )
    lines.append(f"- tests (grep: scripts, rules or template): {code('tests/' + t for t in tests[0])}")
    if tests[1]:
        lines.append(f"- tests quoting only the module name: {code('tests/' + t for t in tests[1])}")
    return lines


HEADER = """<!-- GENERATED by scripts/module_map.py from workflow/rules, scripts, envs and tests.
     Do not edit. Regenerate: python scripts/module_map.py ; CI test: tests/test_module_map.py -->
# Module map

Find the module, then read only the files listed for it. For what has been verified per module see
the [evidence table](evidence.md); for module purpose see the [module guide](../modules/README.md).

**How it is derived.** Rules belong to the module named by their top-level
`if CTX.enabled('<module>'):` guard. Scripts, environments, databases and result directories are the
literal arguments of `CTX.script`, `CTX.env`, `CTX.db`/`CTX.require_db` and `CTX.result` inside
that guard (plus module-level script variables of the same file). "Imported" files are local
helpers found from the scripts' `import` statements. "tests (grep)" lists test files that mention one
of the module's rules, scripts or config template; a second line lists tests that only quote the
module name (short names such as `qc` over-match). Tests that build paths dynamically are missed.
Rules outside any single-module guard are in "Shared rules". Whatever cannot be read from
literals is listed under "Not statically resolved".
"""


def module_section(name: str, entry: Entry, template: str, tests: dict[str, str]) -> list[str]:
    files = entry.scripts | entry.helpers
    hits = test_hits(tests, name, files, template, {n for ns in entry.rules.values() for n in ns})
    lines = [f"### `{name}`", "", f"- config template: `{template}`"]
    lines += render_entry(entry, hits)
    if entry.shared_gated:
        lines.append("- also gates shared rules: " + "; ".join(f"`{item}`" for item in entry.shared_gated))
    if entry.unresolved:
        lines.append("- not statically resolved: " + code(entry.unresolved))
    if not entry.rules:
        lines.append("- note: no rules are defined under a guard for this module (static parse)")
    return lines + [""]


def shared_section(chunk: Chunk, entry: Entry, mentioned: list[str], tests: dict[str, str]) -> list[str]:
    guard = " ".join(chunk.header.rstrip(":").split()) if chunk.header.startswith("if") else "(unconditional)"
    names = ", ".join(n for n, _ in rules_in(chunk))
    lines = [f"### {chunk.file}: {names}", "", f"- guard: `{guard}`"]
    if mentioned:
        lines.append(f"- modules named by the guard: {code(mentioned)}")
    lines += render_entry(
        entry,
        test_hits(
            tests, None, entry.scripts | entry.helpers, None, {n for ns in entry.rules.values() for n in ns}
        ),
    )
    if entry.unresolved:
        lines.append("- not statically resolved: " + code(entry.unresolved))
    return lines + [""]


def render() -> str:
    tests = {
        str(p.relative_to(REPO / "tests")): p.read_text()
        for p in sorted((REPO / "tests").glob("*.py"))
        if p.name != "test_style_ratchet.py"
    }
    modules, shared, _ = analyse()
    templates = config_templates()
    for entry in [*modules.values(), *(item[1] for item in shared)]:
        entry.helpers = helper_closure(entry.scripts)
    lines = [HEADER, "## Modules", ""]
    for name in MODULES:
        lines += module_section(name, modules[name], templates[name], tests)
    lines += ["## Shared rules (not owned by a single module guard)", ""]
    for chunk, entry, mentioned in shared:
        lines += shared_section(chunk, entry, mentioned, tests)
    return "\n".join(lines).rstrip() + "\n"


def main(argv: list[str]) -> int:
    text = render()
    if argv[1:] == ["--check"]:
        if not TARGET.is_file() or TARGET.read_text() != text:
            print(f"{TARGET} is stale; run: python scripts/module_map.py", file=sys.stderr)
            return 1
        return 0
    TARGET.write_text(text)
    print(TARGET)
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))
