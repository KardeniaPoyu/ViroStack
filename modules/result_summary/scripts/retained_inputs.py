"""Encode and check the explicit file selections for retained summary readers."""

from __future__ import annotations

import json
import sys
from dataclasses import dataclass
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "workflow/scripts"))
from lib.abundance_bundle import ABUNDANCE_METRICS  # noqa: E402
from lib.feature_products import name_ok  # noqa: E402
from control.owner_declarations import ordered_owner_data  # noqa: E402


ADAPTERS = {name: spec for name, (_, spec) in ordered_owner_data(ROOT, "legacy_summary_adapters").items()}
NATIVE_TABLE_COLUMNS = {name: tuple(spec["columns"]) for name, spec in ADAPTERS.items() if "columns" in spec}
BUNDLE_SOURCES = {name: tuple(spec["files"]) for name, spec in ADAPTERS.items() if "files" in spec}
RESULT_ADAPTERS = tuple(ADAPTERS)
# Input roles some installed module reads (legacy_summary_readers), plus the abundance matrices the
# summary reads itself. A selected role outside this set would be published as `completed` with empty
# columns, so it is refused (CFG024).
READ_ROLES = frozenset(
    role
    for _, spec in ordered_owner_data(ROOT, "legacy_summary_readers").values()
    for role in spec.get("sources", ())
) | frozenset(ABUNDANCE_METRICS)
# The summary takes clusters only together with members, and the reader of members reads both.
COMPANION_ROLES = {"clusters": "members"}
UNREAD_SOURCE = "CFG024"


def unread_sources(sources):
    """Selected input roles that no installed module reads, in name order."""
    return sorted(
        role for role in sources if role not in READ_ROLES and COMPANION_ROLES.get(role) not in READ_ROLES
    )


def unread_source_message(roles, *, code=True):
    message = (
        f"result_summary has no reader for the selected source(s) {', '.join(roles)}: the module that "
        "reads them is not installed in this checkout"
    )
    return f"{message} ({UNREAD_SOURCE}; see docs/usage/errors.md#cfg023)" if code else message


def available_adapters(sources):
    """Select readers for complete inputs while leaving older direct tables available."""
    names = []
    for name, spec in ADAPTERS.items():
        alternatives = spec.get("alternatives", [spec.get("files", (name,))])
        if any(set(roles) <= sources.keys() for roles in alternatives):
            names.append(name)
    return bound_adapters(names, sources)


def bound_adapters(names, sources):
    """Validate the inputs of each explicitly selected reader."""
    active = []
    for name in names:
        if name in NATIVE_TABLE_COLUMNS:
            if name in sources:
                active.append(name)
            continue
        inputs = BUNDLE_SOURCES[name]
        present = sources.keys() & inputs
        if not present:
            continue
        spec = ADAPTERS[name]
        if "alternatives" in spec:
            if present not in [set(roles) for roles in spec["alternatives"]]:
                raise ValueError(spec["error"])
        else:
            missing = [key for key in inputs if key not in present]
            if missing:
                raise ValueError(f"{name} adapter is missing its companion inputs: {', '.join(missing)}")
        active.append(name)
    return active


@dataclass(frozen=True)
class RetainedInputs:
    sources: dict[str, str]
    named: frozenset[str]
    bundles: frozenset[str]
    statuses: dict[str, str]
    abundance_status: str | None
    abundance_markers: dict[str, str]

    @property
    def dependencies(self) -> tuple[str, ...]:
        """All files referenced by the binding, keeping repeated paths only once."""
        paths = [*self.sources.values(), *self.statuses.values(), *self.abundance_markers.values()]
        if self.abundance_status is not None:
            paths.append(self.abundance_status)
        return tuple(dict.fromkeys(paths))


def _unique_object(pairs):
    value = dict(pairs)
    if len(value) != len(pairs):
        raise ValueError("Retained input binding has a duplicate JSON key")
    return value


def _path(value: object, label: str) -> str:
    if (
        not isinstance(value, str)
        or not value.strip()
        or any(char in value for char in "\x00\n\r")
        or not Path(value).is_absolute()
        or ".." in Path(value).parts
    ):
        raise ValueError(f"{label} requires a bound absolute path")
    return value


def _paths(record: object, label: str, *, folder_keys: bool = False) -> dict[str, str]:
    if not isinstance(record, dict):
        raise ValueError(f"{label} must be a mapping of names to paths")
    paths = {}
    for key, raw in record.items():
        if folder_keys:
            _path(key, f"{label} directory")
        elif not name_ok(key):
            raise ValueError(f"{label} has an invalid identifier {key!r}")
        paths[key] = _path(raw, f"{label}.{key}")
    return paths


def _tables(record: object) -> tuple[dict[str, str], frozenset[str]]:
    if not isinstance(record, dict):
        raise ValueError("Retained tables must be keyed by source")
    values, named = {}, set()
    for name, entry in record.items():
        if not name_ok(name) or not isinstance(entry, dict) or set(entry) != {"path", "reader"}:
            raise ValueError(f"{name!r}: retained table requires path and reader")
        reader = entry["reader"]
        if reader == "native":
            if name not in NATIVE_TABLE_COLUMNS:
                raise ValueError(f"{name}: no named native table reader")
            named.add(name)
        elif reader != "saved":
            raise ValueError(f"{name}: unknown retained table reader {reader!r}")
        values[name] = _path(entry["path"], f"Table {name}")
    return values, frozenset(named)


def _receipt(value: object) -> tuple[str | None, dict[str, str]]:
    if isinstance(value, dict) and set(value) == {"status"}:
        return _path(value["status"], "Abundance status"), {}
    if isinstance(value, dict) and set(value) == {"markers"}:
        return None, _paths(value["markers"], "Abundance markers", folder_keys=True)
    raise ValueError("Choose one native or external abundance provenance receipt")


def _bundles(record: object, sources: dict[str, str]) -> tuple[str | None, dict[str, str]]:
    if not isinstance(record, dict):
        raise ValueError("Retained bundles must be keyed by reader")
    status, markers = None, {}
    for name, entry in record.items():
        if name not in BUNDLE_SOURCES:
            raise ValueError(f"Unknown retained bundle reader {name!r}")
        if not isinstance(entry, dict) or not {"files"} <= entry.keys() <= {"files", "receipt"}:
            raise ValueError(f"{name}: retained bundle requires named file roles")
        files = _paths(entry["files"], f"Bundle {name}")
        if not files or not files.keys() <= set(BUNDLE_SOURCES[name]):
            raise ValueError(f"{name}: unexpected or empty bundle file roles")
        conflicts = sources.keys() & BUNDLE_SOURCES[name]
        if conflicts:
            raise ValueError(f"Retained source roles listed twice: {', '.join(sorted(conflicts))}")
        bound_adapters((name,), files)
        sources.update(files)
        if "receipt" in entry:
            if not ADAPTERS[name].get("receipt"):
                raise ValueError(f"{name}: provenance receipts are not supported for this reader")
            status, markers = _receipt(entry["receipt"])
    return status, markers


def _decode(document: object) -> RetainedInputs:
    required = {"schema_version", "tables", "bundles", "statuses"}
    if (
        not isinstance(document, dict)
        or set(document) != required
        or type(document["schema_version"]) is not int
        or document["schema_version"] != 1
    ):
        raise ValueError("Expected a retained input binding with schema_version 1")
    sources, named = _tables(document["tables"])
    bundle_status, markers = _bundles(document["bundles"], sources)
    statuses = _paths(document["statuses"], "Source statuses")
    if unresolved := statuses.keys() - sources.keys():
        raise ValueError(f"Status has no selected source: {', '.join(sorted(unresolved))}")
    if unread := unread_sources(sources):
        raise ValueError(unread_source_message(unread))
    return RetainedInputs(sources, named, frozenset(document["bundles"]), statuses, bundle_status, markers)


def decode_retained_inputs(raw: str) -> RetainedInputs:
    """Decode only the selection and validate its structure without opening input files."""
    return _decode(json.loads(raw, object_pairs_hook=_unique_object))


def encode_retained_inputs(
    sources: dict[str, str],
    adapters: list[str],
    statuses: dict[str, str],
    *,
    abundance_status: str | None = None,
    abundance_markers: dict[str, str] | None = None,
) -> str:
    """Serialize the selected paths and modes used by the historical summary writers."""
    if not all(name in RESULT_ADAPTERS for name in adapters) or len(set(adapters)) != len(adapters):
        raise ValueError("Expected distinct retained reader names")
    selected = bound_adapters(adapters, sources)
    bundles = {
        name: {"files": {role: sources[role] for role in BUNDLE_SOURCES[name] if role in sources}}
        for name in selected
        if name in BUNDLE_SOURCES
    }
    if abundance_status and abundance_markers:
        raise ValueError("Choose one native or external abundance provenance receipt")
    if abundance_status or abundance_markers:
        receipt_bundles = [name for name in bundles if ADAPTERS[name].get("receipt")]
        if len(receipt_bundles) != 1:
            raise ValueError("Abundance provenance requires a selected abundance bundle")
        bundles[receipt_bundles[0]]["receipt"] = (
            {"status": abundance_status} if abundance_status else {"markers": abundance_markers}
        )
    roles = {role for bundle in bundles.values() for role in bundle["files"]}
    document = {
        "schema_version": 1,
        "tables": {
            name: {"path": path, "reader": "native" if name in selected else "saved"}
            for name, path in sources.items()
            if name not in roles
        },
        "bundles": bundles,
        "statuses": statuses,
    }
    _decode(document)
    return json.dumps(document, sort_keys=True, separators=(",", ":"))
