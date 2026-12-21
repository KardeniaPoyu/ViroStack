"""Write the historical annotation layout from already merged feature observations."""

import argparse
import csv
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
LAYOUT = Path(__file__).resolve().parents[1] / "legacy-columns.json"
sys.path.insert(0, str(ROOT / "workflow/scripts"))
from lib.contracts import read_json  # noqa: E402
from lib.states import COMPLETED, DISABLED, EMPTY_CANDIDATES, public_state  # noqa: E402
from lib.tables import read_tsv  # noqa: E402

SOURCE_FIELDS = ("source", "state", "path", "origin")


def write_compatibility_tsv(path, rows, fields):
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def legacy_source_rows(layout, paths, states, origins, matrices, matrix_origin):
    """Return source rows in the original layout order, including inactive inputs."""
    rows = []
    for name in layout["legacy_sources"]:
        if name in matrices:
            path, state, origin = matrices[name], COMPLETED, matrix_origin
        else:
            alias = layout["source_path_aliases"].get(name)
            path = paths.get(name, paths.get(alias, ""))
            is_import = name in layout["source_imports"] and name in paths
            state = states.get(name, COMPLETED if is_import else DISABLED)
            origin = origins.get(name, "imported" if is_import else "")
        rows.append({"source": name, "state": state, "path": str(path), "origin": origin})
    return rows


def legacy_status(layout, size, *, abundance, origin, policy, metadata):
    """Describe the compatibility outputs using the historical status field order."""
    receipt = {
        "output_schema_version": 1,
        "state": COMPLETED if size else EMPTY_CANDIDATES,
        "catalog_sequences": size,
    }
    if "taxonomy_policy" in metadata:
        receipt["taxonomy_policy"] = metadata["taxonomy_policy"]
    receipt.update(
        abundance=COMPLETED if abundance else DISABLED,
        abundance_origin=origin,
        abundance_policy=policy,
    )
    if origin == "imported":
        receipt["abundance_set_identity"] = "unverified"
    if "feature_columns" in metadata:
        receipt["feature_columns"] = metadata["feature_columns"]
    receipt.update(
        {branch: public_state(metadata.get(branch, DISABLED)) for branch in layout["report_requirements"]}
    )
    return receipt


def _text(value, label):
    if not isinstance(value, str) or not value.strip() or not value.isprintable():
        raise ValueError(f"Invalid {label}: {value!r}")
    return value


def _feature_columns(metadata, observed, aliases, passthrough, requested):
    columns = {}
    for item in metadata:
        name = _text(item["column"], "feature column")
        if name in columns:
            raise ValueError(f"Duplicate feature metadata for {name}")
        columns[name] = aliases.get(name, item.get("compatibility_name") or name)
    for name in observed - columns.keys():
        columns[name] = aliases.get(name, name)
    unknown = (aliases.keys() | passthrough.keys()) - columns.keys()
    if unknown:
        raise ValueError(f"Compatibility references unknown feature columns: {sorted(unknown)}")
    chosen = {}
    for name, target in columns.items():
        for output in dict.fromkeys((target, passthrough.get(name, target))):
            if output not in requested:
                continue
            if output in chosen:
                raise ValueError(f"More than one feature binds legacy column {output!r}")
            chosen[_text(output, "legacy column")] = name
    return chosen


def _source_states(layout, supplied):
    states = {}
    for column, source in layout["source_states"].items():
        record = supplied.get(source, layout["default_state"])
        value = record.get("source_state", record.get("state")) if isinstance(record, dict) else record
        states[column] = public_state(_text(value, f"source state for {source}"))
    return states


def write_annotation(output, rows, columns, *, states, extras, aliases=None, passthrough=None):
    """Project retained cells with the historical header order and CSV record terminators.

    Feature metadata identifies its input column and may name its compatibility column.
    The history's aliases and passthrough map input names to output names. Passthrough
    entries are the explicitly selected historical contributed fields, in configured order.
    Extras are the native legacy headers in their recorded sparse encounter order.
    """
    layout = read_json(LAYOUT)
    identifier = layout["identifier"]
    aliases = {} if aliases is None else aliases
    passthrough = {} if passthrough is None else passthrough
    if isinstance(extras, str):
        raise ValueError("Legacy extras must be an ordered list of column names")
    extras = [_text(name, "legacy extra column") for name in extras]
    sparse, prefixes = set(layout["sparse_columns"]), tuple(layout["sparse_column_prefixes"])
    if unmapped := sorted(
        name for name in set(extras) if name not in sparse and not name.startswith(prefixes)
    ):
        raise ValueError(f"Columns outside the annotation mapping file: {unmapped}")
    header = [*layout["columns"], *passthrough.values(), *extras]
    if len(header) != len(set(header)):
        raise ValueError("Duplicate column in the legacy annotation layout")
    state_cells = _source_states(layout, states)
    supplied = list(rows)
    observed = {column for row in supplied for column in row}
    requested = set(header) - state_cells.keys() - {identifier}
    projection = _feature_columns(columns, observed, aliases, passthrough, requested)
    missing = (set(passthrough.values()) | set(extras)) - projection.keys()
    if missing:
        raise ValueError(f"Retained legacy columns have no bound feature: {sorted(missing)}")
    identifiers = [_text(row.get(identifier), "catalog ID") for row in supplied]
    if len(identifiers) != len(set(identifiers)):
        raise ValueError("Duplicate catalog ID in merged features")
    for row in supplied:
        for name in layout["required_cells"]:
            if row.get(projection.get(name)) in (None, ""):
                raise ValueError(f"{row[identifier]} lacks required legacy field {name!r}")

    output = Path(output)
    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".annotation-view-", dir=output.parent) as directory:
        temporary = Path(directory) / output.name
        with temporary.open("w", newline="", encoding="utf-8") as stream:
            writer = csv.DictWriter(stream, fieldnames=header, delimiter="\t", lineterminator="\r\n")
            writer.writeheader()
            for source in sorted(supplied, key=lambda row: row[identifier]):
                row = {target: source.get(column, "") for target, column in projection.items()}
                writer.writerow({identifier: source[identifier], **row, **state_cells})
        temporary.replace(output)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("features", "columns", "history", "output"):
        parser.add_argument(f"--{name}", type=Path, required=True)
    args = parser.parse_args(argv)
    _, rows = read_tsv(args.features, ("votu",))
    _, columns = read_tsv(args.columns, ("column",))
    history = read_json(args.history)
    write_annotation(
        args.output,
        rows,
        columns,
        states=history["states"],
        extras=history["extras"],
        aliases=history.get("aliases"),
        passthrough=history.get("passthrough"),
    )


if __name__ == "__main__":
    main()
