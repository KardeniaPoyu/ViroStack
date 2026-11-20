"""Definition and validation of versioned, catalog-bound vOTU feature tables."""

import hashlib
import io
import json
import math
import re
import csv
from pathlib import Path, PurePosixPath

from lib.states import COMPLETED, EMPTY_CANDIDATES, FILTERED_ALL, NO_HITS, public_state
from lib.content_hash import file_sha256

FEATURE_TYPE = "votu_features@1"
NAME = re.compile(r"[a-z][a-z0-9_]*\Z")
INTEGER = re.compile(r"[+-]?[0-9]+\Z")
UNAVAILABLE = {NO_HITS, FILTERED_ALL, EMPTY_CANDIDATES}
INPUT_PRODUCTS = {"viral_catalog", "sample_assembly"}
FIELD_TYPES = {"string", "integer", "number", "boolean"}


def name_ok(name):
    return isinstance(name, str) and bool(NAME.fullmatch(name)) and "__" not in name


def field_specs(fields):
    if not isinstance(fields, dict) or not fields:
        raise ValueError("A feature product requires a nonempty fields map")
    for column, definition in fields.items():
        if (
            not name_ok(column)
            or column == "votu"
            or column.endswith("_state")
            or not isinstance(definition, dict)
            or set(definition) != {"type", "unit"}
            or not isinstance(definition["type"], str)
            or definition["type"] not in FIELD_TYPES
            or not isinstance(definition["unit"], str)
            or not definition["unit"].strip()
        ):
            raise ValueError(f"Invalid feature field {column!r}; declare a type and a unit")
    return fields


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


def declared_products(module):
    products = module.get("provides", {})
    if not isinstance(products, dict) or any(not name_ok(name) for name in products):
        raise ValueError("module.yaml provides must map single-underscore identifiers to products")
    return {name: feature_spec(value, native=True) for name, value in products.items()}


def declared_requirements(module):
    requirements = module.get("requires", [])
    if (
        not isinstance(requirements, list)
        or any(not isinstance(kind, str) or kind not in INPUT_PRODUCTS for kind in requirements)
        or len(requirements) != len(set(requirements))
    ):
        raise ValueError(
            f"module.yaml requires must list distinct product types from {sorted(INPUT_PRODUCTS)}"
        )
    return requirements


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
    try:
        return math.isfinite(float(value))
    except ValueError:
        return False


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
        fields = spec["fields"]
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
