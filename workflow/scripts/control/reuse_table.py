"""The product -> input binding table (config/reuse.yaml) as validated, immutable objects."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

from control.config import ConfigError, MODULES, keys, read_yaml

TABLE_RELATIVE = "config/reuse.yaml"
BIND_KINDS = {"sample_column", "input", "module_param"}


@dataclass(frozen=True)
class Bind:
    kind: str
    column: str | None = None
    key: str | None = None
    module: str | None = None
    path: tuple[str, ...] = ()
    when_path: tuple[str, ...] = ()
    when_equals: object = None
    # A condition on the source run's own settings of the reused module (for example the
    # viral_abundance policy its consumers read), checked against its effective configuration.
    source_path: tuple[str, ...] = ()
    source_equals: object = None

    def target(self) -> str:
        if self.kind == "sample_column":
            return f"samples.tsv column {self.column}"
        if self.kind == "input":
            return f"inputs.{self.key}"
        return f"modules.{self.module}." + ".".join(self.path)


@dataclass(frozen=True)
class Product:
    id: str
    path: str
    per_sample: bool
    group: str | None
    when_tool: str | None
    binds: tuple[Bind, ...]


@dataclass(frozen=True)
class ModuleEntry:
    name: str
    upstream: tuple[str, ...]
    omitted_consumers: tuple[str, ...]
    products: tuple[Product, ...]


def malformed(message: str) -> ConfigError:
    return ConfigError(f"{TABLE_RELATIVE}: {message}", code="REU010")


def parse_bind(raw: dict) -> Bind:
    keys(raw, {"kind", "column", "key", "module", "path", "when", "when_source"}, "reuse bind")
    kind = raw.get("kind")
    if kind not in BIND_KINDS:
        raise malformed(f"unknown bind kind {kind!r}")
    when = raw.get("when") or {}
    keys(when, {"path", "equals"}, "reuse bind when")
    source = raw.get("when_source") or {}
    keys(source, {"path", "equals"}, "reuse bind when_source")
    if source and not source.get("path"):
        raise malformed("when_source needs a path")
    if kind == "module_param" and (raw.get("module") not in MODULES or not raw.get("path")):
        raise malformed("module_param binds need a known module and a path")
    return Bind(
        kind=kind,
        column=raw.get("column"),
        key=raw.get("key"),
        module=raw.get("module"),
        path=tuple(raw.get("path") or ()),
        when_path=tuple(when.get("path") or ()),
        when_equals=when.get("equals"),
        source_path=tuple(source.get("path") or ()),
        source_equals=source.get("equals"),
    )


def parse_product(raw: dict) -> Product:
    keys(raw, {"id", "path", "per_sample", "group", "when_tool", "binds"}, "reuse product")
    if not raw.get("id") or not raw.get("path") or not raw.get("binds"):
        raise malformed("every product needs id, path and binds")
    path = raw["path"]
    if path.startswith("/") or ".." in Path(path).parts:
        raise malformed(f"product path must be relative to the source run: {path}")
    per_sample = bool(raw.get("per_sample", False))
    if per_sample != ("{sample}" in path):
        raise malformed(f"per_sample must match the {{sample}} placeholder: {path}")
    binds = tuple(parse_bind(item) for item in raw["binds"])
    return Product(raw["id"], path, per_sample, raw.get("group"), raw.get("when_tool"), binds)


def load_table(repo: Path) -> dict[str, ModuleEntry]:
    raw = read_yaml(Path(repo) / TABLE_RELATIVE)
    keys(raw, {"schema_version", "modules"}, "reuse table")
    if raw.get("schema_version") != 1 or not isinstance(raw.get("modules"), dict):
        raise malformed("schema_version must be 1 and modules a mapping")
    table: dict[str, ModuleEntry] = {}
    for name, item in raw["modules"].items():
        if name not in MODULES:
            raise malformed(f"unknown module {name}")
        keys(item, {"upstream", "omitted_consumers", "products"}, f"reuse table.{name}")
        products = tuple(parse_product(entry) for entry in item.get("products") or ())
        if not products:
            raise malformed(f"{name} lists no products")
        upstream = tuple(item.get("upstream") or ())
        unknown = [module for module in upstream if module not in MODULES]
        if unknown:
            raise malformed(f"{name}: unknown upstream module(s) {unknown}")
        table[name] = ModuleEntry(name, upstream, tuple(item.get("omitted_consumers") or ()), products)
    return table
