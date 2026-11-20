"""Project already decoded legacy cells into the standard feature contract."""

from __future__ import annotations

import hashlib
import sys
from collections.abc import Collection, Sequence
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "workflow/scripts"))
from lib.fasta import sequence_lengths  # noqa: E402
from lib.feature_products import FEATURE_TYPE, feature_spec, name_ok, valid_cell  # noqa: E402
from lib.publish_products import publish_features  # noqa: E402
from lib.states import COMPLETED, EMPTY_CANDIDATES, NO_HITS, public_state  # noqa: E402

Cell = str | int | float | bool | None
RowGroups = dict[str, dict[str, dict[str, Cell]]]
FieldSpecs = dict[str, dict[str, str]]
KEY_PREFIX = "retained_"


def _label(value: str) -> str:
    if not isinstance(value, str) or not value.strip() or value.strip() != value or not value.isprintable():
        raise ValueError(f"Retained display label must be nonempty printable text: {value!r}")
    return value


def _feature_key(label: str) -> str:
    if (
        name_ok(label)
        and label != "votu"
        and not label.endswith("_state")
        and not label.startswith(KEY_PREFIX)
    ):
        return label
    return KEY_PREFIX + hashlib.sha256(label.encode("utf-8")).hexdigest()


def _legacy_cell(value: Cell, label: str) -> str:
    # The legacy CSV writer printed booleans with title case and None as blank.
    # Converting explicitly also distinguishes an observed None from an absent key.
    if value is not None and type(value) not in {str, int, float, bool}:
        raise ValueError(f"{label}: retained values must be scalar CSV cells")
    text = "" if value is None else str(value)
    if not valid_cell(text, "string"):
        raise ValueError(f"{label}: retained value is outside the feature cell contract")
    return text


def _prepare_group(
    rows: dict[str, dict[str, Cell]], expected: set[str], declared: Sequence[str]
) -> tuple[FieldSpecs, dict[str, dict[str, str]]]:
    if not isinstance(rows, dict) or not rows.keys() <= expected:
        raise ValueError("Retained groups must be keyed by known catalog IDs")
    if isinstance(declared, str) or not isinstance(declared, Sequence):
        raise ValueError("Declared retained labels must be an ordered sequence")
    labels = dict.fromkeys(_label(label) for label in declared)
    if len(labels) != len(declared):
        raise ValueError("Declared retained display labels must be distinct")
    prepared = {}
    for identifier, row in rows.items():
        if not isinstance(row, dict):
            raise ValueError(f"{identifier}: retained rows must be mappings in encounter order")
        values = {}
        for label, value in row.items():
            labels[_label(label)] = None
            values[_feature_key(label)] = _legacy_cell(value, f"{identifier}/{label}")
        prepared[identifier] = values
    if not labels:
        raise ValueError("A retained feature group needs at least one observed or declared display label")
    if len({_feature_key(label) for label in labels}) != len(labels):
        raise ValueError("Retained feature identifiers collide")
    fields = {
        _feature_key(label): {"type": "string", "unit": "retained CSV cell", "compatibility_name": label}
        for label in labels
    }
    return fields, prepared


def project_retained_inputs(
    catalog: Path | str,
    directory: Path | str,
    groups: RowGroups,
    source_states: dict[str, str],
    *,
    declared_labels: dict[str, Sequence[str]] | None = None,
    reserved_aliases: Collection[str] = (),
) -> dict[str, dict]:
    """Write temporary standard feature tables for retained observations and their source states."""
    catalog, directory = Path(catalog), Path(directory)
    lengths = sequence_lengths(catalog)
    if not all(lengths.values()):
        raise ValueError("Retained input catalog contains an empty representative")
    expected = set(lengths)
    declared_labels = {} if declared_labels is None else declared_labels
    if (
        not isinstance(groups, dict)
        or not isinstance(source_states, dict)
        or source_states.keys() != groups.keys()
    ):
        raise ValueError("Provide one source state for each retained product")
    if not isinstance(declared_labels, dict) or not declared_labels.keys() <= groups.keys():
        raise ValueError("Declared labels must refer to known retained products")

    claimed = {"votu", *reserved_aliases}
    products, prepared = {}, {}
    for name, rows in groups.items():
        if not isinstance(name, str) or len(parts := name.split(".")) != 2 or not all(map(name_ok, parts)):
            raise ValueError(f"Invalid qualified retained product name: {name!r}")
        if not isinstance(source_states[name], str):
            raise ValueError(f"{name}: expected a public or historical source state")
        source_state = public_state(source_states[name])
        fields, records = _prepare_group(rows, expected, declared_labels.get(name, ()))
        aliases = {field["compatibility_name"] for field in fields.values()}
        if conflicts := aliases & claimed:
            raise ValueError(f"{name}: ambiguous retained display label(s) {sorted(conflicts)}")
        claimed.update(aliases)
        table, status = (directory / f"{name}.{extension}" for extension in ("tsv", "status.json"))
        if any(path.is_dir() or path.resolve() == catalog.resolve() for path in (table, status)):
            raise ValueError(f"{name}: retained output must be a file separate from the catalog")
        products[name] = feature_spec(
            {"type": FEATURE_TYPE, "table": str(table), "status": str(status), "fields": fields}
        )
        prepared[name] = (records, source_state)

    # Validate every group before creating any output. The shared publisher puts
    # the digest-bearing receipt in place after each validated feature table.
    for name, spec in products.items():
        records, source_state = prepared[name]
        state = EMPTY_CANDIDATES if not expected else (COMPLETED if records else NO_HITS)
        publish_features(
            catalog, spec["table"], spec["status"], spec["fields"], records, state, source_state=source_state
        )
    return products
