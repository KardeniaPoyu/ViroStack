"""Module product declarations and validation of catalog-bound vOTU feature tables."""

import hashlib
import io
import json
import math
import re
import csv
from pathlib import Path, PurePosixPath

from lib.states import COMPLETED, EMPTY_CANDIDATES, FILTERED_ALL, NO_HITS, public_state
from lib.content_hash import file_sha256

from lib.legacy_routing import legacy_routes

FEATURE_TYPE = "votu_features@1"
NAME = re.compile(r"[a-z][a-z0-9_]*\Z")
INTEGER = re.compile(r"[+-]?[0-9]+\Z")
NUMBER = re.compile(r"[+-]?(?:[0-9]+\.?[0-9]*|\.[0-9]+)(?:[eE][+-]?[0-9]+)?\Z")
UNAVAILABLE = {NO_HITS, FILTERED_ALL, EMPTY_CANDIDATES}
PRODUCT_TYPES = frozenset(
    {
        "sequence_identity@1",
        "votu_catalog@1",
        "abundance_set@1",
        FEATURE_TYPE,
        "gene_annotations@1",
        "proteins@1",
        "host_links@1",
        "sample_features@1",
        "mag_set@1",
        "mag_features@1",
        "status@1",
    }
)
LEGACY_INPUT_PRODUCTS = frozenset(legacy_routes(Path(__file__).resolve().parents[3])[0])
INPUT_PRODUCTS = PRODUCT_TYPES | LEGACY_INPUT_PRODUCTS
FIELD_TYPES = {"string", "integer", "number", "boolean"}
REQUIRED_METADATA = {"type", "unit"}
OPTIONAL_METADATA = {"description", "compatibility_name"}


def name_ok(name):
    return isinstance(name, str) and bool(NAME.fullmatch(name)) and "__" not in name


def field_specs(fields):
    if not isinstance(fields, dict) or not fields:
        raise ValueError("A feature product requires a nonempty fields map")
    compatibility_names = set()
    for column, definition in fields.items():
        if (
            not name_ok(column)
            or column == "votu"
            or column.endswith("_state")
            or not isinstance(definition, dict)
            or not REQUIRED_METADATA <= set(definition) <= REQUIRED_METADATA | OPTIONAL_METADATA
            or not isinstance(definition["type"], str)
            or definition["type"] not in FIELD_TYPES
            or not isinstance(definition["unit"], str)
            or not definition["unit"].strip()
        ):
            raise ValueError(f"Invalid feature field {column!r}; declare a type and a unit")
        for key in sorted(OPTIONAL_METADATA & definition.keys()):
            value = definition[key]
            if not isinstance(value, str) or not value.strip() or not value.isprintable():
                raise ValueError(f"Feature field {column!r}: {key} must be nonempty printable text")
        if "compatibility_name" in definition:
            alias = definition["compatibility_name"]
            if alias == "votu" or alias != alias.strip() or alias in compatibility_names:
                raise ValueError(
                    f"Feature field {column!r}: invalid or duplicate compatibility_name {alias!r}"
                )
            compatibility_names.add(alias)
    return fields


def retained_feature_fields(fixed, receipt):
    """Extend a declaration with exact new fields from its bound receipt."""
    extra = receipt.get("retained_feature_columns", {})
    if not isinstance(extra, dict) or set(extra) & set(fixed):
        raise ValueError("Retained feature fields must be distinct additions to the declaration")
    return field_specs({**fixed, **extra})


def stable_path(value, *, relative=False):
    if not isinstance(value, str) or not value.strip() or any(c in value for c in "\\\x00\n\r"):
        raise ValueError("Feature product needs a nonempty file path")
    path = PurePosixPath(value)
    if relative and (path.is_absolute() or ".." in path.parts or path == PurePosixPath(".")):
        raise ValueError(f"Feature output must stay under its module result directory: {value}")
    return str(path)


def feature_spec(value, *, native=False):
    if not isinstance(value, dict) or set(value) != {"type", "table", "status", "fields"}:
        raise ValueError("Feature product requires type, table, status, and fields")
    if value["type"] != FEATURE_TYPE:
        raise ValueError(f"Unknown feature product type {value['type']!r}; expected {FEATURE_TYPE}")
    table, status = (stable_path(value[key], relative=native) for key in ("table", "status"))
    if table == status:
        raise ValueError("Feature table and status must be distinct files")
    return {"type": FEATURE_TYPE, "table": table, "status": status, "fields": field_specs(value["fields"])}


def product_spec(value):
    if not isinstance(value, dict) or not isinstance(kind := value.get("type"), str):
        raise ValueError("Product declaration needs a versioned type")
    if kind not in PRODUCT_TYPES:
        raise ValueError(f"Unknown product declaration type {kind!r}")
    options = {key: value[key] for key in ("preferred", "when") if key in value}
    if "preferred" in options and type(options["preferred"]) is not bool:
        raise ValueError("Product preferred must be boolean")
    if "when" in options:
        clause = options["when"]
        if not isinstance(clause, dict) or set(clause) not in (
            {"setting", "equals"},
            {"setting", "contains"},
        ):
            raise ValueError("Product condition needs setting and exactly one of equals or contains")
        setting = clause["setting"]
        if not isinstance(setting, str) or not all(name_ok(part) for part in setting.split(".")):
            raise ValueError("Product condition setting must be a dotted settings path")
    value = {key: item for key, item in value.items() if key not in options}
    if kind == FEATURE_TYPE:
        return {**feature_spec(value, native=True), **options}
    files = value.get("files")
    if set(value) != {"type", "files"} or not isinstance(files, dict) or not files:
        raise ValueError(f"{kind} declaration requires a nonempty files map")
    if any(not name_ok(role) for role in files):
        raise ValueError(f"Invalid file role in {kind} declaration")
    files = {role: stable_path(path, relative=True) for role, path in files.items()}
    if len(set(files.values())) != len(files):
        raise ValueError(f"{kind} declaration must use distinct files for each role")
    return {"type": kind, "files": files, **options}


def declared_products(module, *, include_unrouted=False):
    """Check all declarations. Existing consumers receive only routable feature tables."""
    products = module.get("provides", {})
    if not isinstance(products, dict) or any(not name_ok(name) for name in products):
        raise ValueError("module.yaml provides must map single-underscore identifiers to products")
    checked = {name: product_spec(value) for name, value in products.items()}
    if include_unrouted:
        return checked
    return {
        name: {key: item for key, item in spec.items() if key not in {"when", "preferred"}}
        for name, spec in checked.items()
        if spec["type"] == FEATURE_TYPE
    }


def input_kind(kind):
    if not isinstance(kind, str) or kind not in INPUT_PRODUCTS:
        raise ValueError(f"Unknown required product type {kind!r}; expected one of {sorted(INPUT_PRODUCTS)}")
    return kind


def requirement_spec(value):
    if isinstance(value, str):
        kind = input_kind(value)
        return kind, ("type", kind)
    if isinstance(value, dict) and set(value) == {"optional"}:
        kind = input_kind(value["optional"])
        return {"optional": kind}, ("type", kind)
    if isinstance(value, dict) and set(value) == {"one_of"}:
        choices = value["one_of"]
        if not isinstance(choices, list) or len(choices) < 2:
            raise ValueError("module.yaml requires one_of needs at least two product types")
        kinds = [input_kind(kind) for kind in choices]
        if len(set(kinds)) != len(kinds):
            raise ValueError("module.yaml requires one_of cannot repeat a product type")
        return {"one_of": kinds}, ("one_of", *sorted(kinds))
    raise ValueError("module.yaml requires entries must be a product type, optional or one_of")


def declared_requirements(module, *, include_unrouted=False):
    """Check all requirements and keep legacy runtime binding separate from declarations."""
    requirements = module.get("requires", [])
    if not isinstance(requirements, list):
        raise ValueError("module.yaml requires must be a list")
    checked = []
    seen = set()
    for value in requirements:
        spec, identity = requirement_spec(value)
        if identity in seen:
            raise ValueError(f"module.yaml requires repeats {value!r}")
        seen.add(identity)
        if include_unrouted or (isinstance(spec, str) and spec in LEGACY_INPUT_PRODUCTS):
            checked.append(spec)
    return checked


def external_product(manifest_path):
    manifest = Path(manifest_path)
    document = json.loads(manifest.read_text(encoding="utf-8"))
    if (
        not isinstance(document, dict)
        or set(document) != {"schema_version", "name", "product"}
        or (type(document["schema_version"]) is not int or document["schema_version"] != 1)
        or not name_ok(document["name"])
    ):
        raise ValueError(f"{manifest}: invalid versioned feature import")
    spec = feature_spec(document["product"])
    for key in ("table", "status"):
        spec[key] = str((manifest.parent / spec[key]).resolve())
    return "import." + document["name"], spec


def valid_cell(value, kind):
    if value in {"", "NA"}:
        return True
    if any(char in value for char in "\t\n\r\x00"):
        return False
    if kind == "string":
        return True
    if kind == "integer":
        return bool(INTEGER.fullmatch(value))
    if kind == "boolean":
        return value in {"true", "false"}
    return bool(NUMBER.fullmatch(value)) and math.isfinite(float(value))


def load_features(specifications, catalog, ids, source_names=(), *, results=None):
    """Validate and join feature sources without making unavailable rows numeric zeros."""
    if not isinstance(specifications, dict):
        raise ValueError("Feature sources must be keyed by qualified product name")
    records, columns, sources = {}, [], []
    if not specifications:
        return records, columns, sources
    catalog_digest = file_sha256(catalog)
    for source, value in specifications.items():
        pieces = source.split(".")
        if len(pieces) != 2 or any(not name_ok(part) for part in pieces) or source in source_names:
            raise ValueError(f"Invalid or conflicting feature source {source!r}")
        spec = feature_spec(value)
        path = spec["table"]
        receipt = json.loads(Path(spec["status"]).read_text(encoding="utf-8"))
        data = Path(path).read_bytes()
        if (
            not isinstance(receipt, dict)
            or type(receipt.get("output_schema_version")) is not int
            or (
                receipt["output_schema_version"] != 1
                or receipt.get("catalog_sha256") != catalog_digest
                or receipt.get("table_sha256") != hashlib.sha256(data).hexdigest()
            )
        ):
            raise ValueError(f"{source}: feature table or catalog does not match its status SHA-256")
        word = receipt.get("state")
        if not isinstance(word, str):
            raise ValueError(f"{source}: missing or invalid feature state")
        state = public_state(word)
        if state not in {COMPLETED, *UNAVAILABLE} or (state == EMPTY_CANDIDATES) != (not ids):
            raise ValueError(f"{source}: feature state {state} disagrees with the catalog")
        reader = csv.DictReader(
            io.StringIO(data.decode("utf-8-sig"), newline=""), delimiter="\t", strict=True
        )
        fields = retained_feature_fields(spec["fields"], receipt)
        header = reader.fieldnames or []
        if len(header) != len(set(header)) or set(header) != {"votu", *fields}:
            raise ValueError(f"{path}: expected exactly votu and the declared feature columns")
        names = {field: "__".join((*pieces, field)) for field in fields}
        seen = set()
        for row in reader:
            if None in row or None in row.values() or row["votu"] not in ids or row["votu"] in seen:
                raise ValueError(f"{path}:{reader.line_num}: unknown, duplicate or malformed vOTU row")
            votu = row["votu"]
            seen.add(votu)
            for field, output in names.items():
                cell = row[field]
                if not valid_cell(cell, fields[field]["type"]):
                    raise ValueError(f"{path}:{reader.line_num}: invalid {fields[field]['type']} in {field}")
                records.setdefault(votu, {})[output] = cell
        if bool(seen) != (state == COMPLETED):
            raise ValueError(f"{source}: feature state {state} disagrees with table rows")
        columns.extend(
            {"source": source, "column": names[field], **metadata} for field, metadata in fields.items()
        )
        native = (
            results is not None
            and pieces[0] != "import"
            and all(
                Path(spec[key]).resolve().is_relative_to((results / pieces[0]).resolve())
                for key in ("table", "status")
            )
        )
        sources.append(
            {
                "source": source,
                "state": state,
                "path": path,
                "origin": "this_run" if native else "imported",
            }
        )
    return records, columns, sources
