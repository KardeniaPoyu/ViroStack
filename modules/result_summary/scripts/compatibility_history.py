"""Recover the recorded display order of sparse legacy annotation fields."""

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
LAYOUT = Path(__file__).resolve().parents[1] / "legacy-columns.json"
sys.path.insert(0, str(ROOT / "workflow/scripts"))
from lib.contracts import read_json  # noqa: E402
from lib.feature_products import retained_feature_fields  # noqa: E402
from lib.states import COMPLETED, public_state  # noqa: E402


def _receipts(provenance, products):
    records = {receipt["source"]: receipt for receipt in provenance}
    if len(records) != len(provenance) or records.keys() != products.keys():
        raise ValueError("Merged source receipts must identify each selected product exactly once")
    return records


def _aliases(products, emitter_order, columns, reserved):
    aliases, claimed = {}, set()
    for product in emitter_order:
        for field, descriptor in products[product]["fields"].items():
            if "compatibility_name" not in descriptor:
                continue
            alias = descriptor["compatibility_name"]
            column = f"{product}.{field}"
            if column not in columns:
                raise ValueError(f"Legacy owner column {column!r} is absent from the merged features")
            if alias in claimed or alias in reserved:
                raise ValueError(f"Ambiguous legacy column {alias!r}")
            claimed.add(alias)
            aliases[column] = alias
    return aliases


def _observed(product, receipt, fields, identifiers):
    history = receipt.get("observed_fields")
    if not isinstance(history, dict) or not history.keys() <= identifiers:
        raise ValueError(f"{product}: missing or invalid sparse field history")
    if receipt["state"] == COMPLETED and not history:
        raise ValueError(f"{product}: completed features require sparse field history")
    for identifier, columns in history.items():
        if (
            not isinstance(columns, list)
            or any(not isinstance(column, str) or column not in fields for column in columns)
            or len(columns) != len(set(columns))
        ):
            raise ValueError(f"{product}: invalid observed fields for {identifier!r}")
    return history


def in_mapping(name, layout):
    """Whether the mapping file admits ``name`` as a sparse column (listed, or under a listed prefix)."""
    return (
        isinstance(name, str)
        and name not in layout["columns"]
        and (
            name in layout["sparse_columns"]
            or any(name.startswith(prefix) for prefix in layout["sparse_column_prefixes"])
        )
    )


def _extra_columns(rows, products, receipts, emitter_order, aliases, sparse, identifier):
    """Sparse columns in first-met order; only the mapping file's sparse columns enter the view."""
    identifiers = {row[identifier] for row in rows}
    histories = []
    for product in emitter_order:
        fields = products[product]["fields"]
        dynamic = {
            field: aliases[f"{product}.{field}"]
            for field in fields
            if in_mapping(aliases.get(f"{product}.{field}"), sparse)
        }
        if dynamic:
            history = _observed(product, receipts[product], fields, identifiers)
            histories.append((product, dynamic, history))

    extras = {}
    for row in sorted(rows, key=lambda item: item[identifier]):
        votu = row[identifier]
        for product, dynamic, history in histories:
            observed = history.get(votu, ())
            for field, alias in dynamic.items():
                if field not in observed and row.get(f"{product}.{field}") not in (None, ""):
                    raise ValueError(f"{product}: missing sparse history for {votu!r}/{alias}")
            for field in observed:
                if field in dynamic:
                    extras[dynamic[field]] = None
    return list(extras)


def _state(value):
    word = value.get("source_state", value.get("state")) if isinstance(value, dict) else value
    if not isinstance(word, str):
        raise ValueError("Legacy source state must be recorded as a public or historical word")
    return public_state(word)


def _source_states(receipts, roles, states, allowed):
    if not roles.keys() <= receipts.keys() or not set(roles.values()) <= allowed:
        raise ValueError("Legacy source roles must bind selected products to recognized sources")
    if len(roles) != len(set(roles.values())):
        raise ValueError("More than one feature receipt owns a legacy source state")
    result = {name: _state(value) for name, value in states.items()}
    for product, name in roles.items():
        state = _state(receipts[product])
        if name in result and result[name] != state:
            raise ValueError(f"Legacy state for {name!r} disagrees with its selected product")
        result[name] = state
    return result


def build_history(
    rows, columns, products, provenance, *, emitter_order, source_roles=None, passthrough=None, states=None
):
    """Return the inputs to write_annotation from retained order and source states."""
    layout = read_json(LAYOUT)
    rows = list(rows)
    identifier = layout["identifier"]
    if len({row[identifier] for row in rows}) != len(rows):
        raise ValueError("Duplicate catalog ID in merged feature history")
    names = [column["column"] for column in columns]
    if len(names) != len(set(names)):
        raise ValueError("Duplicate column in merged feature metadata")
    if (
        not isinstance(emitter_order, (list, tuple))
        or len(emitter_order) != len(set(emitter_order))
        or not set(emitter_order) <= products.keys()
    ):
        raise ValueError("Legacy emitter order must list distinct selected product names")
    receipts = _receipts(provenance, products)
    products = {
        name: {**spec, "fields": retained_feature_fields(spec["fields"], receipts[name])}
        for name, spec in products.items()
    }
    fixed = set(layout["columns"])
    alias_map = _aliases(products, emitter_order, set(names), {*layout["source_states"], identifier})
    passthrough = {} if passthrough is None else passthrough
    if not passthrough.keys() <= set(names):
        raise ValueError("Legacy passthrough references unknown feature columns")
    targets = set(passthrough.values())
    if len(targets) != len(passthrough) or targets.intersection(fixed | set(alias_map.values())):
        raise ValueError("Legacy passthrough column collides with another output")
    return {
        "states": _source_states(
            receipts, source_roles or {}, states or {}, set(layout["source_states"].values())
        ),
        "aliases": alias_map,
        "passthrough": dict(passthrough),
        "extras": _extra_columns(rows, products, receipts, emitter_order, alias_map, layout, identifier),
    }
