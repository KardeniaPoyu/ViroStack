"""Serialize bound products and declare their file dependencies for summary assembly."""

import json
import sys
from dataclasses import dataclass
from pathlib import Path

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / "workflow/scripts"))
from control.product_bindings import BindingError, Product, check_roles  # noqa: E402
from lib.contracts import inside, read_fields, read_json, schema_registry  # noqa: E402
from lib.feature_products import FEATURE_TYPE, feature_spec, name_ok  # noqa: E402

ABUNDANCE_KIND = "abundance_set@1"


@dataclass(frozen=True)
class SummaryInputs:
    features_json: str
    abundance_json: str | None
    dependencies: tuple[str, ...]


def _json(value):
    return json.dumps(value, ensure_ascii=False, sort_keys=True, separators=(",", ":"), allow_nan=False)


def _absolute_path(value):
    path = Path(value)
    if not path.is_absolute():
        raise ValueError(f"Summary inputs need already bound absolute paths: {value}")
    return str(path.resolve())


def _binding(product, kind):
    if not isinstance(product, Product) or product.kind != kind:
        raise ValueError(f"Expected a bound {kind} product")
    pieces = product.name.split(".")
    if len(pieces) != 2 or not all(name_ok(part) for part in pieces):
        raise ValueError(f"Invalid qualified product name: {product.name!r}")
    if product.origin not in {"this_run", "imported"} or (
        (product.origin == "imported") != (pieces[0] == "import")
    ):
        raise ValueError(f"Invalid origin for bound product {product.name!r}")
    files = {role: _absolute_path(path) for role, path in product.files.items()}
    if len(set(files.values())) != len(files):
        raise ValueError(f"{product.name}: file roles must be distinct")
    return files


def _imported_members(product, manifest, roles, schema):
    try:
        document = read_json(manifest)
        if not isinstance(document, dict) or set(document) != {"metadata", "files"}:
            raise ValueError("Abundance manifest needs metadata and file roles")
        read_fields(document["metadata"], schema["fields"], manifest)
        raw = document["files"]
        if not isinstance(raw, dict) or raw.keys() != roles:
            raise ValueError("Abundance manifest must name all four matrix roles")
        members = {role: str(inside(manifest.parent, raw[role])) for role in raw}
        if len({str(manifest), *members.values()}) != len(members) + 1:
            raise ValueError("Abundance manifest must bind distinct matrix files")
    except (KeyError, OSError, TypeError, ValueError) as exc:
        raise BindingError(f"{product.name}: {exc}", "CFG022") from exc
    return members


def _abundance_input(product, external):
    files = _binding(product, ABUNDANCE_KIND)
    schemas = schema_registry(REPO / "schemas")
    schema = schemas[ABUNDANCE_KIND]
    roles = set(schema["members"])
    check_roles(ABUNDANCE_KIND, files, schemas)
    if "manifest" not in files:
        raise BindingError(f"{product.name}: abundance binding must include its manifest", "CFG022")
    manifest = Path(files["manifest"])
    if product.origin == "imported":
        members = _imported_members(product, manifest, roles, schema)
        for role in roles & files.keys():
            if files[role] != members[role]:
                raise BindingError(
                    f"{product.name}: role {role} disagrees with the selected manifest", "CFG022"
                )
        if external is not None:
            for path in members.values():
                if _absolute_path(external(path)) != path:
                    raise BindingError(f"Imported member binding changed path: {path}", "CFG022")
    else:
        if not roles <= files.keys():
            raise BindingError(f"{product.name}: a producer must declare all four matrix roles", "CFG022")
        members = {role: files[role] for role in roles}
        if len({Path(path).parent for path in members.values()}) != 1:
            raise BindingError(f"{product.name}: expected one abundance policy directory", "CFG022")
    files = {"manifest": str(manifest), **members}
    return {"manifest": str(manifest), "origin": product.origin, "files": files}


def bind_summary_inputs(features, abundance=None, *, external=None):
    """Freeze the caller's selection. Imported manifest members may be registered by `external`."""
    dependencies = set()
    declarations = {}
    for product in features:
        files = _binding(product, FEATURE_TYPE)
        if product.name in declarations:
            raise ValueError(f"Duplicate feature binding {product.name!r}")
        declarations[product.name] = feature_spec({"type": FEATURE_TYPE, **files, "fields": product.fields})
        dependencies.update(files.values())
    bound = _abundance_input(abundance, external) if abundance is not None else None
    if bound:
        dependencies.update(bound["files"].values())
    return SummaryInputs(_json(declarations), _json(bound) if bound else None, tuple(sorted(dependencies)))
