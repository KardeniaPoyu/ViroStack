"""Continue a run of an earlier workflow: `init --import-layout LAYOUT --from-run DIR --from-stage NAME`.

The layout file (docs/usage/import-layouts.md) says, as data, where the earlier workflow wrote what
ViroStack can take over: one folder per sample; per-sample path templates for reads, contigs and viral
candidates (with an optional provenance table, and fallbacks chosen by a value in a per-sample table);
run-level products (vOTU catalog, clusters, members, abundance matrices, bound as `init --catalog`
binds them, control.adopt_products); and per stage the completion marker and the ViroStack modules
whose work the stage already did.

Everything is checked before anything is written (IMP001-IMP006). Files of the earlier run are read
where they are, never copied or changed; a pilot writes subsets of the tables as new files under the
project. The databases file lists what the generated configuration needs, found by loading it the way
`check` does (control.inspection). The import is recorded in inputs/imported-from-NAME.json (path,
size, mtime; SHA-256 of the small tables, of the layout file and of a recipe file).
"""

from __future__ import annotations

import csv
import glob
import hashlib
import json
import re
import shlex
import string
import tempfile
import textwrap
from collections import Counter
from dataclasses import dataclass, field
from datetime import datetime, timezone
from pathlib import Path, PurePosixPath
from types import SimpleNamespace
from typing import Any

import yaml

from control.config import MODULES, ConfigError, imported_membership_error
from control.identity import file_hash
from control.import_products import (
    CANDIDATE_READERS,
    CATALOG_ROLE,
    CLUSTER_ROLE,
    LAYOUT_BINDINGS,
    MATRIX_ROLES,
    MEMBER_ROLE,
    NO_MAGS_MODULES,
    RECIPE_BINDINGS,
    ROLE_DECLARATIONS,
    RUN_ROLES,
    TPM_ROLE,
    by_kind_role,
    product_key,
)
from lib.fasta import read_fasta

DEFAULT_RECIPE = "reads-to-virome-ecology"
SCHEMA_VERSION = 1
NAME = re.compile(r"[a-z0-9][a-z0-9-]*")
STAGE_NAME = re.compile(r"[A-Za-z0-9][A-Za-z0-9_-]*")
SAMPLE_ID = re.compile(r"[A-Za-z0-9][A-Za-z0-9_.-]*")  # control.config: samples-table ids
COLUMNS = ("read1", "read2", "contigs", "viral_candidates")
FASTA_COLUMNS = ("contigs", "viral_candidates")
CANDIDATE_COLUMN = LAYOUT_BINDINGS["candidate_column"]
RECORD_FORMAT = "virostack-layout-import/1"
SHOWN = 8


# ---------------------------------------------------------------------------------------------------
# The layout file


@dataclass(frozen=True)
class Condition:
    table: str
    column: str
    values: tuple[str, ...]
    missing_table: str  # "allowed" or "refused"


@dataclass(frozen=True)
class Fallback:
    columns: dict[str, str]
    when: Condition
    reason: str


@dataclass(frozen=True)
class SampleProduct:
    name: str
    columns: dict[str, str]
    fallback: Fallback | None = None
    provenance: tuple[str, str] | None = None  # (table template, id column)
    note: str = ""
    caller_support: bool = False


@dataclass(frozen=True)
class Marker:
    path: str
    row: tuple[str, str] | None
    status_column: str
    pass_value: str
    sample_count_column: str | None


@dataclass(frozen=True)
class Stage:
    name: str
    title: str
    marker: Marker
    also_finished_by: tuple[str, ...]
    sample_products: tuple[str, ...]
    run_products: tuple[str, ...]
    replaces: tuple[str, ...]

    def columns(self, layout: Layout) -> list[str]:
        return [c for name in self.sample_products for c in layout.sample_products[name].columns]


@dataclass(frozen=True)
class Layout:
    path: Path
    sha256: str
    name: str
    description: str
    folders: str
    name_pattern: re.Pattern | None
    sample_products: dict[str, SampleProduct]
    run_products: dict[str, str]
    members: tuple[str, str] | None  # (id column, sample column) of the members table
    stages: dict[str, Stage]

    @property
    def full_name(self) -> str:
        return f"from-{self.name}"


class _Reader:
    """Checks one layout file; every problem is IMP005 naming the file and the key."""

    def __init__(self, path: Path):
        self.path = path

    def fail(self, where: str, detail: str):
        raise ConfigError(f"import layout {self.path}: {where}: {detail}", code="IMP005")

    def mapping(self, value: Any, where: str, required=(), optional=()) -> dict:
        if not isinstance(value, dict):
            self.fail(where, "must be a mapping")
        unknown = sorted(str(key) for key in set(value) - set(required) - set(optional))
        if unknown:
            allowed = ", ".join([*required, *optional])
            self.fail(where, f"unknown key {', '.join(unknown)} (allowed: {allowed})")
        absent = [key for key in required if key not in value]
        if absent:
            self.fail(where, f"needs {', '.join(absent)}")
        return value

    def text(self, value: Any, where: str) -> str:
        if not isinstance(value, str) or not value.strip():
            self.fail(where, "must be a non-empty text")
        return value

    def names(self, value: Any, where: str) -> tuple[str, ...]:
        if not isinstance(value, list) or not all(isinstance(item, str) and item for item in value):
            self.fail(where, "must be a list of names")
        if len(set(value)) != len(value):
            self.fail(where, "lists a name twice")
        return tuple(value)

    def template(self, value: Any, where: str, per_sample: bool) -> str:
        """A path relative to the run; per-sample templates name {sample}, run-level ones nothing."""
        text = self.text(value, where)
        try:
            fields = [
                (name, spec, conversion) for _, name, spec, conversion in string.Formatter().parse(text)
            ]
        except ValueError as exc:
            self.fail(where, f"bad template {text!r}: {exc}")
        used = [item for item in fields if item[0] is not None]
        if any(item != ("sample", "", None) for item in used):
            self.fail(where, f"bad template {text!r}: the only placeholder is {{sample}}")
        if per_sample and not used:
            self.fail(where, f"bad template {text!r}: a per-sample path must contain {{sample}}")
        if not per_sample and used:
            self.fail(where, f"bad template {text!r}: a run-level path cannot contain {{sample}}")
        pure = PurePosixPath(text)
        if pure.is_absolute() or ".." in pure.parts or "\\" in text or text.startswith("~"):
            self.fail(where, f"bad template {text!r}: give a path relative to the run directory, without ..")
        return text


def load_layout(path: Path) -> Layout:
    """Read and check a layout file (IMP005); nothing in the earlier run is read here."""
    path = Path(path).expanduser().resolve()
    reader = _Reader(path)
    if not path.is_file():
        raise ConfigError(f"--import-layout: no layout file {path}", code="IMP005")
    try:
        data = yaml.safe_load(path.read_text())
    except (OSError, UnicodeDecodeError, yaml.YAMLError) as exc:
        raise ConfigError(f"import layout {path}: not readable YAML: {exc}", code="IMP005") from exc
    top = reader.mapping(
        data,
        "top level",
        ("schema_version", "name", "description", "samples", "stages"),
        ("sample_products", "run_products"),
    )
    if top["schema_version"] != SCHEMA_VERSION:
        reader.fail("schema_version", f"must be {SCHEMA_VERSION}, not {top['schema_version']!r}")
    name = reader.text(top["name"], "name")
    if not NAME.fullmatch(name):
        reader.fail("name", f"{name!r} must be lower-case letters, digits and hyphens (it names files)")
    samples = reader.mapping(top["samples"], "samples", ("folders",), ("name_pattern",))
    folders = reader.template(samples["folders"], "samples.folders", per_sample=False)
    pattern = None
    if "name_pattern" in samples:
        try:
            pattern = re.compile(reader.text(samples["name_pattern"], "samples.name_pattern"))
        except re.error as exc:
            reader.fail("samples.name_pattern", f"not a regular expression: {exc}")
    named = top.get("sample_products") or {}
    if not isinstance(named, dict):
        reader.fail("sample_products", "must map product names to their columns")
    products = {key: _sample_product(reader, key, value) for key, value in named.items()}
    run_products, members = _run_products(reader, top.get("run_products") or {})
    stages_data = top["stages"]
    if not isinstance(stages_data, dict) or not stages_data:
        reader.fail("stages", "must map at least one stage name to its description")
    stages = {key: _stage(reader, key, value, products, run_products) for key, value in stages_data.items()}
    for stage in stages.values():
        strange = [other for other in stage.also_finished_by if other not in stages or other == stage.name]
        if strange:
            reader.fail(f"stages.{stage.name}.also_finished_by", f"not another stage: {', '.join(strange)}")
    return Layout(
        path=path,
        sha256=file_hash(path),
        name=name,
        description=reader.text(top["description"], "description").strip(),
        folders=folders,
        name_pattern=pattern,
        sample_products=products,
        run_products=run_products,
        members=members,
        stages=stages,
    )


def _columns(reader: _Reader, value: Any, where: str) -> dict[str, str]:
    columns = reader.mapping(value, where, (), COLUMNS)
    if not columns:
        reader.fail(where, f"names at least one of {', '.join(COLUMNS)}")
    return {key: reader.template(text, f"{where}.{key}", per_sample=True) for key, text in columns.items()}


def _sample_product(reader: _Reader, name: str, value: Any) -> SampleProduct:
    where = f"sample_products.{name}"
    if not isinstance(name, str) or not STAGE_NAME.fullmatch(name):
        reader.fail(where, "a product name is letters, digits, _ and -")
    data = reader.mapping(value, where, ("columns",), ("fallback", "provenance", "note"))
    columns = _columns(reader, data["columns"], f"{where}.columns")
    fallback = provenance = None
    caller_support = False
    if "fallback" in data:
        spec = reader.mapping(data["fallback"], f"{where}.fallback", ("columns", "when"), ("reason",))
        alternative = _columns(reader, spec["columns"], f"{where}.fallback.columns")
        if set(alternative) != set(columns):
            reader.fail(f"{where}.fallback.columns", f"must name the same columns: {', '.join(columns)}")
        when = reader.mapping(
            spec["when"], f"{where}.fallback.when", ("table", "column", "values"), ("missing_table",)
        )
        values = when["values"]
        if not isinstance(values, list) or not values or not all(isinstance(v, str) and v for v in values):
            reader.fail(f"{where}.fallback.when.values", "must be a non-empty list of texts")
        missing = when.get("missing_table", "refused")
        if missing not in ("allowed", "refused"):
            reader.fail(f"{where}.fallback.when.missing_table", f"allowed or refused, not {missing!r}")
        condition = Condition(
            reader.template(when["table"], f"{where}.fallback.when.table", per_sample=True),
            reader.text(when["column"], f"{where}.fallback.when.column"),
            tuple(values),
            missing,
        )
        reason = reader.text(spec["reason"], f"{where}.fallback.reason") if "reason" in spec else ""
        fallback = Fallback(alternative, condition, reason.strip())
    if "provenance" in data:
        if len(columns) != 1 or next(iter(columns)) not in FASTA_COLUMNS or fallback:
            reader.fail(
                f"{where}.provenance",
                "goes with a product of one FASTA column (contigs or viral_candidates) and no fallback",
            )
        spec = reader.mapping(
            data["provenance"], f"{where}.provenance", ("table", "id_column"), ("caller_support",)
        )
        caller_support = spec.get("caller_support", False)
        if type(caller_support) is not bool or (
            caller_support and ("viral_candidates" not in columns or spec["id_column"] != "candidate_id")
        ):
            reader.fail(
                f"{where}.provenance.caller_support",
                "must be a boolean; true requires viral_candidates with id_column candidate_id",
            )
        provenance = (
            reader.template(spec["table"], f"{where}.provenance.table", per_sample=True),
            reader.text(spec["id_column"], f"{where}.provenance.id_column"),
        )
    note = reader.text(data["note"], f"{where}.note").strip() if "note" in data else ""
    return SampleProduct(name, columns, fallback, provenance, note, caller_support)


def _run_products(reader: _Reader, value: Any) -> tuple[dict[str, str], tuple[str, str] | None]:
    data = reader.mapping(value, "run_products", (), RUN_ROLES)
    paths: dict[str, str] = {}
    members = None
    for role, spec in data.items():
        where = f"run_products.{role}"
        if role == MEMBER_ROLE:
            spec = reader.mapping(spec, where, ("path", "id_column", "sample_column"))
            members = (
                reader.text(spec["id_column"], f"{where}.id_column"),
                reader.text(spec["sample_column"], f"{where}.sample_column"),
            )
            spec = spec["path"]
        paths[role] = reader.template(spec, where, per_sample=False)
    return paths, members


def _stage(reader: _Reader, name: Any, value: Any, products: dict, run_products: dict) -> Stage:
    where = f"stages.{name}"
    if not isinstance(name, str) or not STAGE_NAME.fullmatch(name):
        reader.fail(where, "a stage name is letters, digits, _ and -")
    data = reader.mapping(
        value,
        where,
        ("marker", "replaces"),
        ("title", "also_finished_by", "sample_products", "run_products"),
    )
    spec = reader.mapping(
        data["marker"],
        f"{where}.marker",
        ("path", "status_column", "pass_value"),
        ("row", "sample_count_column"),
    )
    row = None
    if "row" in spec:
        selected = reader.mapping(spec["row"], f"{where}.marker.row", ("column", "value"))
        row = (
            reader.text(selected["column"], f"{where}.marker.row.column"),
            reader.text(selected["value"], f"{where}.marker.row.value"),
        )
    count = spec.get("sample_count_column")
    marker = Marker(
        reader.template(spec["path"], f"{where}.marker.path", per_sample=False),
        row,
        reader.text(spec["status_column"], f"{where}.marker.status_column"),
        reader.text(spec["pass_value"], f"{where}.marker.pass_value"),
        reader.text(count, f"{where}.marker.sample_count_column") if count is not None else None,
    )
    sample = reader.names(data.get("sample_products", []), f"{where}.sample_products")
    unknown = [item for item in sample if item not in products]
    if unknown:
        reader.fail(f"{where}.sample_products", f"not in sample_products: {', '.join(unknown)}")
    columns = [c for item in sample for c in products[item].columns]
    if len(set(columns)) != len(columns):
        reader.fail(f"{where}.sample_products", "two products fill the same samples.tsv column")
    roles = reader.names(data.get("run_products", []), f"{where}.run_products")
    unknown = [item for item in roles if item not in run_products]
    if unknown:
        reader.fail(f"{where}.run_products", f"not in run_products: {', '.join(unknown)}")
    _check_roles(reader, f"{where}.run_products", set(roles))
    if not sample and not roles:
        reader.fail(where, "imports nothing: list sample_products or run_products")
    replaces = reader.names(data["replaces"], f"{where}.replaces")
    unknown = [item for item in replaces if item not in MODULES]
    if unknown:
        reader.fail(f"{where}.replaces", f"not ViroStack modules: {', '.join(unknown)}")
    title = reader.text(data["title"], f"{where}.title").strip() if "title" in data else name
    also = reader.names(data.get("also_finished_by", []), f"{where}.also_finished_by")
    return Stage(name, title, marker, also, sample, roles, replaces)


def _check_roles(reader: _Reader, where: str, roles: set[str]) -> None:
    """The combinations `init --catalog` accepts (control.adopt_products.collect)."""
    if not roles:
        return
    if CATALOG_ROLE not in roles:
        reader.fail(where, "run products need the catalog: tables are checked against its sequence ids")
    matrices = roles & set(MATRIX_ROLES)
    if matrices and matrices != set(MATRIX_ROLES):
        reader.fail(where, f"the abundance matrices come all four or none ({', '.join(MATRIX_ROLES)})")
    if (MEMBER_ROLE in roles) != (CLUSTER_ROLE in roles):
        reader.fail(where, "members and clusters come together or not at all")
    if CLUSTER_ROLE in roles and not matrices:
        reader.fail(where, "members and clusters come with the four abundance matrices")


# ---------------------------------------------------------------------------------------------------
# Options


def requested(args: Any) -> bool:
    """Whether any import option was given."""
    names = ("import_layout", "from_run", "from_stage", "pilot_samples", "pilot_votus", "no_mags")
    return any(getattr(args, name, None) not in (None, False) for name in names)


def check_options(args: Any, project: Path) -> Layout:
    """Refuse option combinations that cannot describe one import (IMP004); returns the layout."""
    from control.adopt_products import FLAGS

    if not getattr(args, "import_layout", None):
        raise ConfigError(
            "--from-run, --from-stage, --pilot-samples, --pilot-votus and --no-mags need --import-layout",
            code="IMP004",
        )
    if not args.from_run or not args.from_stage:
        raise ConfigError("--import-layout needs --from-run DIR and --from-stage NAME", code="IMP004")
    catalog_flags = ["--" + name.replace("_", "-") for name in FLAGS if getattr(args, name, None)]
    if catalog_flags:
        raise ConfigError(
            f"--import-layout finds the catalog and matrices itself; leave out {', '.join(catalog_flags)}",
            code="IMP004",
        )
    for flag, value in (("--pilot-samples", args.pilot_samples), ("--pilot-votus", args.pilot_votus)):
        if value is not None and value < 1:
            raise ConfigError(f"{flag} must be a positive number, not {value}", code="IMP004")
    run = Path(args.from_run).expanduser().resolve()
    if project == run or run in project.parents:
        raise ConfigError(
            f"--project {project} is inside the run {run}; nothing may be written there", code="IMP004"
        )
    layout = load_layout(args.import_layout)
    if args.from_stage not in layout.stages:
        raise ConfigError(
            f"--from-stage {args.from_stage}: the layout {layout.name} has the stages "
            f"{', '.join(layout.stages)}",
            code="IMP004",
        )
    if args.pilot_votus and CATALOG_ROLE not in layout.stages[args.from_stage].run_products:
        raise ConfigError(
            f"--pilot-votus needs a stage that imports the vOTU catalog; {args.from_stage} has no vOTUs",
            code="IMP004",
        )
    return layout


# ---------------------------------------------------------------------------------------------------
# Scanning the earlier run


@dataclass
class Found:
    """What a checked run offers: samples in order and every file the import uses."""

    layout: Layout
    run: Path
    stage: Stage
    marker: dict[str, Any]
    samples: list[str]
    rows: dict[str, dict[str, str]]
    files: list[dict[str, Any]] = field(default_factory=list)
    products: dict[str, Any] | None = None
    fallback: dict[str, list[str]] = field(default_factory=dict)
    without_sequences: dict[str, list[str]] = field(default_factory=dict)


def _some(items: list[str]) -> str:
    more = f"\n  ... and {len(items) - SHOWN} more" if len(items) > SHOWN else ""
    return "\n  " + "\n  ".join(items[:SHOWN]) + more


def _usable(path: Path) -> bool:
    return path.is_file() and path.stat().st_size > 0


def _problem(path: Path) -> str:
    return f"empty: {path}" if path.is_file() else f"missing: {path}"


def _record(role: str, path: Path, sample: str | None = None, digest: bool = False, **extra: Any) -> dict:
    stat = path.stat()
    entry: dict[str, Any] = {"role": role}
    if sample:
        entry["sample"] = sample
    entry["path"] = str(path)
    if path.resolve() != path:
        entry["resolved"] = str(path.resolve())
    entry["bytes"] = stat.st_size
    entry["mtime"] = datetime.fromtimestamp(stat.st_mtime, timezone.utc).isoformat()
    if digest:
        entry["sha256"] = file_hash(path)
    entry.update(extra)
    return entry


def _table(path: Path) -> tuple[list[str], list[dict[str, str]]]:
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        return list(reader.fieldnames or []), list(reader)


def stage_marker(layout: Layout, run: Path, stage: Stage) -> tuple[Path, dict[str, str]]:
    """The stage's completion marker, or that of a stage listed in also_finished_by (IMP001)."""
    names = [stage.name, *stage.also_finished_by]
    for name in names:
        marker = layout.stages[name].marker
        path = run / marker.path
        if not path.is_file():
            continue
        _, rows = _table(path)
        if marker.row:
            column, value = marker.row
            row = next((r for r in rows if r.get(column) == value), None)
            wanted = f"a row with {column} {value}"
        else:
            row = rows[0] if rows else None
            wanted = "a row"
        status = (row or {}).get(marker.status_column)
        if row is None or status != marker.pass_value:
            found = "no such row" if row is None else f"{marker.status_column} {status!r}"
            raise ConfigError(
                f"{path} does not record {wanted} with {marker.status_column} {marker.pass_value} "
                f"(found: {found})",
                code="IMP001",
            )
        return path, row
    wanted = " or ".join(str(run / layout.stages[name].marker.path) for name in names)
    finished = [
        other.name
        for other in layout.stages.values()
        if other.name not in names and (run / other.marker.path).is_file()
    ]
    hint = ""
    if finished:
        hint = f"; the marker of {', '.join(finished)} exists, so `--from-stage {finished[0]}` would work"
    raise ConfigError(f"{stage.title} of {layout.name} is not finished: no {wanted}{hint}", code="IMP001")


def sample_folders(layout: Layout, run: Path) -> list[str]:
    """Sample names (folder names) in sorted order; IMP001 without any, IMP003 for unusable names."""
    paths = sorted(
        Path(p) for p in glob.glob(f"{glob.escape(str(run))}/{layout.folders}") if Path(p).is_dir()
    )
    names = [path.name for path in paths]
    if not names:
        raise ConfigError(
            f"no sample folders match {layout.folders} in {run}: not a run of {layout.name}, or the "
            "layout's samples.folders is wrong",
            code="IMP001",
        )
    repeated = sorted({name for name in names if names.count(name) > 1})
    if repeated:
        raise ConfigError(f"two sample folders share a name: {', '.join(repeated)}", code="IMP003")
    unsafe = [n for n in names if not SAMPLE_ID.fullmatch(n)]
    unsafe += [n for n in names if layout.name_pattern and not layout.name_pattern.fullmatch(n)]
    if unsafe:
        raise ConfigError(
            "sample folders whose names ViroStack cannot use as sample ids: "
            + ", ".join(dict.fromkeys(unsafe)),
            code="IMP003",
        )
    return sorted(names)


def _condition(table: Path, when: Condition) -> tuple[bool, str]:
    """(whether the fallback may stand in, the recorded value or '' when none is recorded)."""
    value = ""
    if table.is_file():
        _, rows = _table(table)
        value = (rows[0].get(when.column) or "").strip() if rows else ""
    if not value:
        return when.missing_table == "allowed", ""
    return value in when.values, value


def _with_provenance(
    fasta: Path, table: Path, id_column: str, sample: str, missing: list[str], differing: list[str]
) -> int | None:
    """Number of sequences, or None. An empty FASTA is accepted when the provenance table lists none."""
    if not _usable(table) or not fasta.is_file():
        missing += [_problem(path) for path in (table, fasta) if not _usable(path)]
        return None
    columns, rows = _table(table)
    if id_column not in columns:
        differing.append(f"{table}: no {id_column} column")
        return None
    listed = [row[id_column] for row in rows]
    if any(not name or not name.strip() for name in listed):
        differing.append(f"sample {sample}: blank or missing {id_column} in {table}")
        return None
    if fasta.stat().st_size == 0 and listed:
        missing.append(f"empty: {fasta} (its provenance table lists {len(listed)} sequence ids)")
        return None

    duplicates = sorted(name for name, count in Counter(listed).items() if count > 1)
    if duplicates:
        differing.append(f"sample {sample}: duplicate IDs in {table}: {', '.join(duplicates[:3])}")
        return None

    by_id = {row[id_column]: row for row in rows}
    seen = set()
    try:
        for name, sequence in read_fasta(fasta):
            if name in seen:
                raise ValueError(f"duplicate FASTA ID {name} in {fasta.name}")
            if not sequence:
                raise ValueError(f"empty sequence for {name} in {fasta.name}")
            seen.add(name)
            digest = (by_id.get(name, {}).get("sequence_sha256") or "").strip()
            if digest and hashlib.sha256(sequence.upper().encode()).hexdigest() != digest.lower():
                raise ValueError(
                    f"sequence_sha256 disagrees for {name} between {fasta.name} and {table.name}"
                )
    except ValueError as exc:
        differing.append(f"sample {sample}: {exc}")
        return None

    if seen != set(listed):
        odd = sorted(seen ^ set(listed))[:3]
        differing.append(
            f"sample {sample}: {fasta.name} has {len(seen)} sequences, {table.name} lists "
            f"{len(listed)} (differing: {', '.join(odd)})"
        )
        return None
    return len(seen)


@dataclass
class Chosen:
    paths: dict[str, Path]
    records: list[dict[str, Any]]
    fallback: bool = False
    sequences: int | None = None


def _choose(run: Path, sample: str, product: SampleProduct, missing: list, differing: list) -> Chosen | None:
    """The files one sample product comes from, checked; None after recording what is wrong."""

    def paths(columns: dict[str, str]) -> dict[str, Path]:
        return {column: run / template.format(sample=sample) for column, template in columns.items()}

    primary = paths(product.columns)
    if product.provenance:
        ((column, fasta),) = primary.items()
        table = run / product.provenance[0].format(sample=sample)
        count = _with_provenance(fasta, table, product.provenance[1], sample, missing, differing)
        if count is None:
            return None
        records = [
            _record(column, fasta, sample, sequences=count),
            _record(f"{column}_provenance", table, sample, digest=True),
        ]
        if product.caller_support:
            primary["viral_candidates_provenance"] = table
        return Chosen(primary, records, sequences=count)
    chosen, fallback, extra = primary, False, []
    if product.fallback:
        table = run / product.fallback.when.table.format(sample=sample)
        if table.is_file():
            extra.append(_record(f"{product.name}_condition", table, sample, digest=True))
    if not all(_usable(path) for path in primary.values()):
        if product.fallback is None:
            missing += [_problem(path) for path in primary.values() if not _usable(path)]
            return None
        when = product.fallback.when
        allowed, value = _condition(table, when)
        if not allowed:
            why = (
                f"{table.name} records {when.column} {value}"
                if value
                else f"{table} records no {when.column}"
            )
            missing += [
                f"{_problem(path)} ({why}, so the fallback cannot stand in)"
                for path in primary.values()
                if not _usable(path)
            ]
            return None
        alternative = paths(product.fallback.columns)
        if not all(_usable(path) for path in alternative.values()):
            missing += [
                _problem(path) for path in [*primary.values(), *alternative.values()] if not _usable(path)
            ]
            return None
        chosen, fallback = alternative, True
    source = "fallback" if fallback else "primary"
    records = [_record(column, path, sample, source=source) for column, path in chosen.items()]
    return Chosen(chosen, records + extra, fallback=fallback)


def scan(layout: Layout, from_run: Path, stage_name: str) -> Found:
    """Check the run for the stage; raises IMP001-IMP003 and reads nothing more than it needs."""
    run = Path(from_run).expanduser().resolve()
    if not run.is_dir():
        raise ConfigError(f"--from-run: {run} is not a directory", code="IMP001")
    stage = layout.stages[stage_name]
    marker, row = stage_marker(layout, run, stage)
    folders = sample_folders(layout, run)
    count_column = layout.stages[stage_name].marker.sample_count_column
    recorded = (row.get(count_column) or "").strip() if count_column else ""
    if recorded.isdigit() and int(recorded) != len(folders):
        raise ConfigError(
            f"{marker} records {recorded} samples, {run} has {len(folders)} sample folders "
            f"({layout.folders}): {', '.join(folders)}",
            code="IMP003",
        )
    found = Found(layout, run, stage, {"path": str(marker), **row}, list(folders), {})
    found.files.append(_record("stage_marker", marker, digest=True))
    missing: list[str] = []
    differing: list[str] = []
    for role in stage.run_products:
        if not _usable(run / layout.run_products[role]):
            missing.append(_problem(run / layout.run_products[role]))
    for sample in folders:
        row_paths = {column: "" for column in COLUMNS}
        records: list[dict[str, Any]] = []
        complete = True
        for name in stage.sample_products:
            product = layout.sample_products[name]
            chosen = _choose(run, sample, product, missing, differing)
            if chosen is None:
                complete = False
                continue
            row_paths.update({column: str(path) for column, path in chosen.paths.items()})
            records += chosen.records
            if chosen.fallback:
                found.fallback[name] = [*found.fallback.get(name, []), sample]
            if chosen.sequences == 0:
                found.without_sequences[name] = [*found.without_sequences.get(name, []), sample]
        if complete:
            found.rows[sample] = row_paths
            found.files += records
    if missing:
        raise ConfigError(
            f"{len(missing)} files of the run are missing or empty (run {run}):{_some(missing)}",
            code="IMP002",
        )
    if differing:
        raise ConfigError(f"sequences do not match their provenance tables:{_some(differing)}", code="IMP003")
    if stage.run_products:
        found.products = _run_tables(layout, run, stage, folders)
        if found.products["samples"]:
            found.samples = list(found.products["samples"])
        for role in stage.run_products:
            path = run / layout.run_products[role]
            found.files.append(_record(role, path, digest=ROLE_DECLARATIONS[role].get("checksum", True)))
    return found


def _run_tables(layout: Layout, run: Path, stage: Stage, folders: list[str]) -> dict[str, Any]:
    """The run-level tables, validated like `init --catalog` and against the sample folders."""
    from control import adopt_products

    paths = {role: run / layout.run_products[role] for role in stage.run_products}
    try:
        # The layout names its member manifest's id column: the membership rules are applied below.
        products = adopt_products.collect(
            SimpleNamespace(
                abundance_dir=None, members_id_column=None, **{role: paths.get(role) for role in RUN_ROLES}
            )
        )
    except ConfigError as exc:
        raise ConfigError(f"the run-level tables of {run} do not agree: {exc}", code="IMP003") from exc
    columns = products["samples"]
    if columns and set(columns) != set(folders):
        odd = sorted(set(columns) ^ set(folders))
        raise ConfigError(
            f"the abundance matrices have sample columns {', '.join(columns)}; {run} has sample folders "
            f"{', '.join(folders)} (differing: {', '.join(odd)})",
            code="IMP003",
        )
    if MEMBER_ROLE in paths:
        id_column, sample_column = layout.members
        members: set[str] = set()
        named: set[str] = set()
        member_table, cluster_table = paths[MEMBER_ROLE], paths[CLUSTER_ROLE]
        with member_table.open(newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            if not {id_column, sample_column} <= set(reader.fieldnames or []):
                raise ConfigError(
                    f"{member_table}: needs {id_column} and {sample_column} columns", code="IMP003"
                )
            for row in reader:
                members.add(row[id_column])
                named.add(row[sample_column])
        foreign = sorted(named - set(folders))
        if foreign:
            raise ConfigError(
                f"{member_table} names samples without a folder: {', '.join(foreign)}", code="IMP003"
            )
        with cluster_table.open() as handle:
            listed = [
                m for line in handle if line.strip() for m in line.rstrip("\r\n").split("\t")[-1].split(",")
            ]
        unknown = sorted(set(listed) - members)
        if unknown:
            raise ConfigError(
                f"{cluster_table}: {len(unknown)} cluster members are not in {member_table.name}: "
                f"{', '.join(unknown[:5])}",
                code="IMP003",
            )
        # The rest of the catalog's membership rules: no member twice, one manifest row each (audit V54).
        message = imported_membership_error(member_table, cluster_table, id_column)
        if message:
            raise ConfigError(f"the run-level tables of {run} do not agree: {message}", code="IMP003")
    products["votu_ids"] = adopt_products.catalog_ids(Path(products[CATALOG_ROLE]))
    products["votus"] = len(products["votu_ids"])
    return products


# ---------------------------------------------------------------------------------------------------
# Writing the project


def _pilot_tables(found: Found, keep_samples: list[str], votus: int | None, out: Path) -> dict[str, Any]:
    """Write the pilot subset of the run-level tables to `out`; returns products naming the subsets."""
    products = found.products
    catalog = Path(products[CATALOG_ROLE])
    order = products["votu_ids"]
    wanted = set(order[:votus] if votus else order)
    out.mkdir(parents=True)
    with catalog.open() as source, (out / catalog.name).open("w") as target:
        keep = False
        for line in source:
            if line.startswith(">"):
                keep = (line[1:].split() or [""])[0] in wanted
            if keep:
                target.write(line)
    imports: dict[str, Any] = {}
    if CLUSTER_ROLE in products["imports"]:
        clusters = Path(products["imports"][CLUSTER_ROLE])
        with clusters.open() as source, (out / clusters.name).open("w") as target:
            target.writelines(line for line in source if line.strip() and line.split("\t", 1)[0] in wanted)
        imports = {MEMBER_ROLE: products["imports"][MEMBER_ROLE], CLUSTER_ROLE: out / clusters.name}
    for role in MATRIX_ROLES if TPM_ROLE in products["imports"] else ():
        path = Path(products["imports"][role])
        with path.open(newline="") as handle:
            rows = list(csv.reader(handle, delimiter="\t"))
        columns = [0] + [rows[0].index(sample) for sample in keep_samples]
        with (out / path.name).open("w", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
            for index, row in enumerate(rows):
                if index == 0 or (row and row[0] in wanted):
                    writer.writerow([row[c] for c in columns])
        imports[role] = out / path.name
    samples = keep_samples if products["samples"] else []
    return {CATALOG_ROLE: out / catalog.name, "imports": imports, "samples": samples, "votus": len(wanted)}


def configure(recipe: dict[str, Any], found: Found, products: dict | None, no_mags: bool) -> dict:
    """The recipe with the run's products bound and the modules the stage replaces switched off."""
    from control import adopt_products

    layout, stage = found.layout, found.stage
    done = f"Off: {stage.title} of {layout.name} did this; imported, not rerun (top of this file)."
    if products:
        input_name = RECIPE_BINDINGS["catalog_input"]
        inputs = [entry for entry in recipe.get("inputs") or [] if entry["name"] != input_name]
        comment = (
            f"The vOTU representatives from {stage.title} of {layout.name}, read in place (top of this file)."
        )
        recipe = dict(recipe, inputs=[{"name": input_name, "comment": comment}, *inputs])
        recipe = adopt_products.apply(recipe, products)
    modules = []
    for entry in recipe["modules"]:
        entry = dict(entry)
        if entry["name"] in stage.replaces:
            # Settings of a step the earlier run did would describe work that did not happen here.
            entry = {"name": entry["name"], "enabled": False, "comment": done}
        elif no_mags and entry["name"] in NO_MAGS_MODULES:
            entry.update(enabled=False, comment="Off: --no-mags.")
        modules.append(entry)
    return dict(recipe, modules=modules)


def check_recipe(configured: dict[str, Any], found: Found) -> None:
    """Imported candidates need a module that reads them (IMP004)."""
    enabled = {entry["name"] for entry in configured["modules"] if entry["enabled"]}
    if CANDIDATE_COLUMN in found.stage.columns(found.layout) and not enabled & CANDIDATE_READERS.keys():
        names = " and ".join(CANDIDATE_READERS)
        verb = "is" if len(CANDIDATE_READERS) == 1 else "are"
        note = f" ({names} {verb} off)" if names else ""
        raise ConfigError(
            f"recipe {configured['name']!r} uses no viral candidates{note}, "
            f"but stage {found.stage.name} imports them; import a later stage or choose a recipe that "
            "builds the vOTU catalog",
            code="IMP004",
        )


def _sample_table(found: Found, samples: list[str]) -> str:
    from control.recipes import SAMPLE_HEADER

    columns = SAMPLE_HEADER[1:]
    if any(found.rows.get(sample, {}).get("viral_candidates_provenance") for sample in samples):
        columns = [*columns, "viral_candidates_provenance"]
    rows = ["\t".join(["sample", *columns])]
    rows += ["\t".join([s] + [found.rows.get(s, {}).get(column, "") for column in columns]) for s in samples]
    return "\n".join(rows) + "\n"


def needed_databases(repo: Path, configured: dict[str, Any], found: Found, project_id: str) -> list[str]:
    """The databases the generated configuration asks for, found as `check` finds them (RES001).

    The configuration is written with the full sample table and an empty databases file to a
    temporary directory and loaded by Snakemake (control.inspection); any other problem is IMP006.
    """
    from control.inspection import required_databases
    from control.recipes import render_config

    with tempfile.TemporaryDirectory(prefix="virostack-import-") as tmp:
        root = Path(tmp)
        (root / "samples.tsv").write_text(_sample_table(found, found.samples))
        config = root / "configs" / "inspect" / "config.yaml"
        config.parent.mkdir(parents=True)
        (config.parent / "databases.yaml").write_text("{}\n")
        config.write_text(render_config(configured, project_id, run_directory="runs/inspect"))
        names, problem = required_databases(repo, config)
    if problem:
        raise ConfigError(
            f"the configuration this import would write does not load ({problem['code']}): "
            f"{problem['message']}",
            code="IMP006",
        )
    return names


def database_entries(repo: Path, recipe: dict[str, Any], names: list[str]) -> list[dict[str, str]]:
    """Entries for databases.yaml: the recipe's note for each id it describes, the registry's otherwise."""
    from databases.manage import load_registry

    notes = {item["id"]: item for item in recipe["resources"]}
    listed = [notes[item["id"]] for item in recipe["resources"] if item["id"] in names]
    others = [name for name in names if name not in notes]
    registry = load_registry(Path(repo) / "resources/databases/registry.yaml") if others else {}
    for name in others:
        summary = (registry.get(name) or {}).get("summary", "Not in the database registry")
        listed.append(
            {"id": name, "tool": "a selected tool", "how": f"{summary}. `check` prints how to get it."}
        )
    return listed


def _preamble(
    found: Found, recipe: dict, samples: list[str], products: dict | None, record: str, project: Path
) -> list[str]:
    """The comment block that opens the config: what came from where in the earlier run."""
    layout, stage = found.layout, found.stage
    off = [e["name"] for e in recipe["modules"] if not e["enabled"] and e["name"] in stage.replaces]

    def shown(path: Any) -> str:
        path = Path(path)
        if found.run in path.parents:
            return str(path.relative_to(found.run))
        if project in path.parents:
            return f"{path.relative_to(project)} (pilot subset, in the project)"
        return str(path)

    def item(target: str, source: str) -> str:
        return f"  {target:<30}{source}"

    lines = [
        f"Continues the run {found.run} from stage {stage.name} ({stage.title}) of {layout.name}",
        *textwrap.wrap(f"(`pipeline.py init --import-layout`). {layout.description}", width=100),
        f"Import layout: {layout.path} (SHA-256 {layout.sha256}).",
        f"Read in place, never copied or changed; sizes, times, checksums: {record}.",
        f"Stage marker: {shown(found.marker['path'])} "
        f"({stage.marker.status_column} {stage.marker.pass_value}). In that run:",
    ]
    for name in stage.sample_products:
        product = layout.sample_products[name]
        for column, template in product.columns.items():
            note = f" ({product.note})" if product.note else ""
            lines.append(item(f"samples.tsv {column}", f"{template}{note}"))
        fallback = [s for s in samples if s in found.fallback.get(name, [])]
        if fallback:
            reason = f" ({product.fallback.reason})" if product.fallback.reason else ""
            templates = ", ".join(product.fallback.columns.values())
            lines.append(item("", f"{len(fallback)} use {templates}{reason}"))
        none = [s for s in samples if s in found.without_sequences.get(name, [])]
        if none:
            lines.append(item("", f"no sequences (empty FASTA, provenance lists none): {', '.join(none)}"))
    if products:
        imports = products["imports"]
        lines.append(
            item(
                f"inputs.{RECIPE_BINDINGS['catalog_input']}",
                f"{shown(products[CATALOG_ROLE])} ({products['votus']} vOTUs)",
            )
        )
        consumers = {entry["name"] for entry in recipe["modules"]}
        targets = RECIPE_BINDINGS["targets"]
        selected = {name: targets[name] for name in sorted(consumers & targets.keys())}
        if TPM_ROLE in imports:
            merge_targets = [
                f"{name}.{spec['merge_imports']}"
                for name, spec in selected.items()
                if "merge_imports" in spec
            ]
            tables = [shown(imports[role]) for role in RUN_ROLES if role in imports]
            for label in merge_targets:
                lines.append(item(label, ", ".join(tables[:2]) + ","))
                lines += [item("", ", ".join(tables[i : i + 2]) + ",") for i in range(2, len(tables), 2)]
                lines[-1] = lines[-1].rstrip(",")
            if not merge_targets:
                lines.append(item("not bound", LAYOUT_BINDINGS["unbound_import_note"]))
            sources = by_kind_role(imports)
            for name, spec in selected.items():
                if binding := spec.get("bind"):
                    lines.append(item(f"{name} {binding['parameter']}", shown(sources[product_key(binding)])))
    if off:
        lines.append(f"Off because {stage.title} of {layout.name} did them: {', '.join(off)}.")
    enabled = {e["name"] for e in recipe["modules"] if e["enabled"]}
    if (
        CANDIDATE_READERS
        and CANDIDATE_COLUMN in stage.columns(layout)
        and CANDIDATE_READERS.keys() <= enabled
    ):
        readers = " and ".join(f"{description} ({owner})" for owner, description in CANDIDATE_READERS.items())
        lines.append(f"ViroStack runs {readers} on the candidates.")
    return [f"# {line}".rstrip() for line in lines]


def write_project(
    repo: Path,
    project: Path,
    found: Found,
    recipe_value: str,
    project_id: str,
    *,
    pilot_samples: int | None = None,
    pilot_votus: int | None = None,
    no_mags: bool = False,
    command: list[str] | None = None,
) -> dict[str, Any]:
    """Write the samples table, configuration, databases file, next steps and the import record.

    Refuses (PRJ001) before writing anything when one of its files exists. A pilot writes its own
    samples table and subsets under inputs/NAME-pilot/ and its own configuration and run directory;
    pilot and full import share configs/from-NAME/databases.yaml (written by whichever comes first).
    """
    from control.recipes import load_recipe, render_config, render_databases, render_next_steps

    layout = found.layout
    recipe = load_recipe(repo, recipe_value)
    pilot = bool(pilot_samples or pilot_votus)
    name = f"{layout.full_name}-pilot" if pilot else layout.full_name
    config = project / "configs" / name / "config.yaml"
    databases = project / "configs" / layout.full_name / "databases.yaml"
    inputs = project / "inputs" / f"{layout.name}-pilot" if pilot else project / "inputs"
    samples_file = inputs / "samples.tsv" if pilot else project / "samples.tsv"
    record_file = inputs / f"imported-from-{layout.name}.json"
    required = [config, samples_file, record_file] + ([inputs] if pilot else [])
    existing = [str(path) for path in required if path.exists()]
    if existing:
        raise ConfigError("Refusing to overwrite: " + ", ".join(existing), code="PRJ001")

    full = configure(recipe, found, found.products, no_mags)
    check_recipe(full, found)
    if databases.exists():
        entries = yaml.safe_load(databases.read_text()) or {}
        names = list(entries) if isinstance(entries, dict) else []
    else:
        names = needed_databases(repo, full, found, project_id)
    resources = database_entries(repo, recipe, names)

    samples = found.samples[:pilot_samples] if pilot_samples else list(found.samples)
    products = found.products
    if products and pilot:
        products = _pilot_tables(found, samples, pilot_votus, inputs)
    configured = dict(configure(recipe, found, products, no_mags), resources=resources)
    record_name = record_file.relative_to(project).as_posix()
    preamble = _preamble(found, configured, samples, products, record_name, project)
    if pilot:
        extent = f"the first {len(samples)} samples"
        if pilot_votus:
            extent += f" and the first {products['votus']} vOTUs"
        preamble.append(f"# PILOT: {extent}; subsets and samples table in {inputs.relative_to(project)}/.")
    text = render_config(
        configured,
        project_id,
        samples=samples_file.relative_to(project).as_posix(),
        run_directory=f"runs/{name}-001",
        databases=f"../{layout.full_name}/databases.yaml",
        preamble=preamble,
    )

    inputs.mkdir(parents=True, exist_ok=True)
    samples_file.write_text(_sample_table(found, samples))
    written = [samples_file]
    if not databases.exists():
        databases.parent.mkdir(parents=True, exist_ok=True)
        databases.write_text(render_databases(configured))
        written.append(databases)
    config.parent.mkdir(parents=True, exist_ok=True)
    config.write_text(text)
    written.append(config)
    steps = project / "NEXT-STEPS.md"
    if not steps.exists():
        columns = ", ".join(c for c in COLUMNS if c in found.stage.columns(layout))
        first = (
            f"Review `{samples_file}`: it was filled from the run {found.run}"
            + (f" ({columns})" if columns else "")
            + f". Do not edit files of that run; the import is recorded in `{record_file}`."
        )
        steps.write_text(render_next_steps(configured, project, config, databases, first, repo=repo))
        written.append(steps)

    keep = set(samples)
    record: dict[str, Any] = {
        "format": RECORD_FORMAT,
        "written_at": datetime.now(timezone.utc).isoformat(),
        "command": shlex.join(command or []),
        "virostack": _virostack(repo),
        "layout": {
            "name": layout.name,
            "path": str(layout.path),
            "sha256": layout.sha256,
            "description": layout.description,
        },
        "source": {
            "run": str(found.run),
            "stage": found.stage.name,
            "title": found.stage.title,
            "marker": found.marker,
        },
        "recipe": recipe["name"],
        "recipe_file": recipe.get("origin"),
        "configuration": config.relative_to(project).as_posix(),
        "samples": samples,
        "modules_replaced": [e["name"] for e in configured["modules"] if e["name"] in found.stage.replaces],
        "modules_enabled": [e["name"] for e in configured["modules"] if e["enabled"]],
        "databases": [item["id"] for item in resources],
        "files": [entry for entry in found.files if entry.get("sample") in (None, *keep)],
        "pilot": None,
    }
    if pilot:
        subsets = [products[CATALOG_ROLE], *products["imports"].values()] if products else []
        record["pilot"] = {
            "samples": pilot_samples,
            "votus": pilot_votus,
            "written": [
                _record("pilot_subset", Path(path), digest=True)
                for path in subsets
                if inputs in Path(path).parents
            ],
        }
    record_file.write_text(json.dumps(record, indent=2, ensure_ascii=False) + "\n")
    written.append(record_file)
    return {
        "config": config,
        "record": record_file,
        "written": written,
        "samples": len(samples),
        "votus": products["votus"] if products else None,
        "next_steps": steps if steps in written else None,
    }


def _virostack(repo: Path) -> dict[str, Any]:
    """Which code wrote the import: the git commit (and whether it was clean) or the frozen release."""
    from control import lock

    release = (Path(repo) / "release.json").is_file()
    problem = None if release else lock.checkout_problem(Path(repo))
    return {
        "checkout": str(repo),
        "commit": None if release else (lock.head_commit(Path(repo)) or None),
        "uncommitted_changes": problem,
        "release": Path(repo).name if release else None,
    }
