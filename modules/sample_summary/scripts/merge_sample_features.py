"""Merge declared sample features and project retained compatibility views."""

import argparse
import csv
import hashlib
import io
import json
import sys
import tempfile
from pathlib import Path

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / "workflow/scripts"))
from lib.content_hash import file_sha256  # noqa: E402
from lib.contracts import read_fields, read_json, schema_registry, validate_product  # noqa: E402
from lib.feature_products import name_ok  # noqa: E402
from lib.states import COMPLETED, DISABLED, UNAVAILABLE, write_status  # noqa: E402
from lib.tables import write_tsv  # noqa: E402

KIND = "sample_features@1"


def _sha(data):
    return hashlib.sha256(data).hexdigest()


def _paths(name, spec):
    if (
        not isinstance(name, str)
        or len(name.split(".")) != 2
        or not all(name_ok(segment) for segment in name.split("."))
    ):
        raise ValueError(f"Invalid qualified sample feature product name: {name!r}")
    if not isinstance(spec, dict) or set(spec) != {"type", "origin", "files"}:
        raise ValueError(f"{name}: expected a versioned sample feature binding")
    if spec["type"] != KIND or spec["origin"] not in {"this_run", "imported"}:
        raise ValueError(f"{name}: invalid kind or origin")
    files = spec["files"]
    if not isinstance(files, dict) or set(files) != {"table", "status"}:
        raise ValueError(f"{name}: expected table and status file roles")
    table, status = (Path(files[role]).resolve() for role in ("table", "status"))
    if table == status:
        raise ValueError(f"{name}: table and status must be distinct files")
    return table, status


def _read_feature_product(name, table, status, samples, schemas):
    receipt_hash = file_sha256(status)
    record = read_json(status)
    state = read_fields(record, schemas["status@1"]["fields"], status, allow_extra=True)
    if record.get("sample_ids") != samples:
        raise ValueError(f"{name}: recorded sample axis differs from the requested axis")
    fields = record.get("columns")
    if (
        not isinstance(fields, list)
        or not fields
        or any(
            not isinstance(field, dict) or not name_ok(field.get("name")) or field["name"] == "sample_id"
            for field in fields
        )
    ):
        raise ValueError(f"{name}: expected ordered declarations for the additional sample columns")
    digest = record.get("table_sha256")
    if file_sha256(table) != digest:
        raise ValueError(f"{name}: sample table digest differs from its status")
    checked = validate_product(table, schemas[KIND], columns=fields)[""]
    if not {row["sample_id"] for row in checked} <= set(samples):
        raise ValueError(f"{name}: table contains samples outside the requested axis")
    raw = table.read_bytes()
    if _sha(raw) != digest or file_sha256(status) != receipt_hash:
        raise ValueError(f"{name}: sample feature changed during validation")
    # Validation may convert numbers to Python scalars. Read the same hashed bytes
    # for publication so original formatting and missing markers are retained.
    with io.StringIO(raw.decode("utf-8"), newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    receipt = {
        "state": state["state"],
        "table_sha256": digest,
        "status_sha256": receipt_hash,
    }
    return fields, rows, receipt


def _read_layout(legacy):
    if legacy is None:
        return {}, {}, {}
    if not isinstance(legacy, dict) or set(legacy) - {"views", "passthrough", "skipped"}:
        raise ValueError("Legacy layout expects views, passthrough and skipped groups")
    views, passthrough, skipped = (legacy.get(name, {}) for name in ("views", "passthrough", "skipped"))
    if not all(isinstance(group, dict) for group in (views, passthrough, skipped)):
        raise ValueError("Legacy layout groups must be named objects")
    names = [name for group in (views, passthrough, skipped) for name in group]
    if len(set(names)) != len(names) or not all(
        name_ok(name) and name != "sample_features" for name in names
    ):
        raise ValueError("Legacy table names must be distinct safe output basenames")
    if any(state not in {DISABLED, UNAVAILABLE} for state in skipped.values()):
        raise ValueError("Skipped legacy tables must be disabled or unavailable")
    if any(
        not isinstance(reference, dict) or set(reference) != {"path", "sha256"}
        for reference in passthrough.values()
    ):
        raise ValueError("Retained compatibility inputs require path and sha256")
    return views, passthrough, skipped


def _view_rows(columns, projections, rows):
    prepared = []
    if not isinstance(projections, list) or not projections:
        raise ValueError("Legacy view requires ordered row projections")
    for projection in projections:
        if not isinstance(projection, dict) or set(projection) - {"fields", "constants", "entries"}:
            raise ValueError("A legacy row projection expects fields, constants or count entries")
        fields, constants = projection.get("fields", {}), projection.get("constants", {})
        if not isinstance(fields, dict) or not isinstance(constants, dict):
            raise ValueError("Legacy fields and constants must be named objects")
        entries = projection.get("entries")
        expanded = set()
        if entries is not None:
            if (
                not isinstance(entries, dict)
                or set(entries) != {"field", "label", "count"}
                or not all(isinstance(value, str) and value for value in entries.values())
            ):
                raise ValueError("Legacy count entries need a source field and two output columns")
            expanded = {entries["label"], entries["count"]}
            if len(expanded) != 2:
                raise ValueError("Legacy entry columns must be distinct")
        bound = fields.keys() | constants.keys() | expanded
        if len(bound) != len(fields) + len(constants) + len(expanded) or bound != set(columns):
            raise ValueError("Legacy row projection must bind every output column exactly once")
        prepared.append((fields, constants, entries))
    for row in rows:
        for fields, constants, entries in prepared:
            sources = set(fields.values()) | ({entries["field"]} if entries else set())
            if not sources <= row.keys():
                raise ValueError(f"Incomplete legacy row projection for sample {row['sample_id']}")
            values = {**constants, **{column: row[source] for column, source in fields.items()}}
            if entries is None:
                yield values
                continue
            pairs = json.loads(row[entries["field"]])
            if not isinstance(pairs, list) or any(
                not isinstance(pair, list)
                or len(pair) != 2
                or not isinstance(pair[0], str)
                or type(pair[1]) is not int
                or pair[1] < 0
                for pair in pairs
            ):
                raise ValueError(f"Invalid legacy count entries for sample {row['sample_id']}")
            for label, count in pairs:
                yield {**values, entries["label"]: label, entries["count"]: count}


def merge_sample_features(samples, products, outdir, *, legacy=None, schema_dir=None):
    """Join the declared inputs on sample ID without interpreting any feature classes."""
    if (
        not isinstance(samples, list)
        or not all(isinstance(sample, str) and sample.strip() for sample in samples)
        or len(set(samples)) != len(samples)
    ):
        raise ValueError("Samples must be an ordered list of distinct nonempty IDs")
    if not isinstance(products, dict):
        raise ValueError("Sample features must be keyed by qualified product name")
    schemas = schema_registry(Path(schema_dir) if schema_dir is not None else REPO / "schemas")
    inputs = {name: _paths(name, spec) for name, spec in products.items()}
    views, passthrough, skipped = _read_layout(legacy)
    outdir = Path(outdir)
    protected = {path for pair in inputs.values() for path in pair}
    protected |= {Path(reference["path"]).resolve() for reference in passthrough.values()}
    names = ["sample_features.tsv", "sample_features.status.json"]
    names.extend(f"{name}.tsv" for name in (*views, *passthrough))
    if legacy is not None:
        names.append("status.json")
    if any((outdir / name).resolve() in protected for name in names):
        raise ValueError("Sample feature merge cannot overwrite any input file")

    rows = {sample: {"sample_id": sample} for sample in samples}
    fields, provenance = [], []
    for name in sorted(inputs):
        table, status = inputs[name]
        columns, source_rows, receipt = _read_feature_product(name, table, status, samples, schemas)
        fields.extend({**field, "name": f"{name}.{field['name']}", "nullable": True} for field in columns)
        for row in source_rows:
            rows[row["sample_id"]].update(
                {f"{name}.{key}": value for key, value in row.items() if key != "sample_id"}
            )
        provenance.append({"name": name, "origin": products[name]["origin"], **receipt})

    heading = ["sample_id", *(field["name"] for field in fields)]
    outdir.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".sample-features-", dir=outdir) as temp:
        stage = Path(temp)
        table = stage / "sample_features.tsv"
        write_tsv(table, ({key: row.get(key) for key in heading} for row in rows.values()), heading)
        write_status(
            stage / "sample_features.status.json",
            COMPLETED,
            origin="this_run",
            sample_ids=samples,
            columns=fields,
            table_sha256=file_sha256(table),
            sources=provenance,
        )
        if legacy is not None:
            for name, view in views.items():
                if not isinstance(view, dict) or set(view) != {"columns", "rows"}:
                    raise ValueError(f"{name}: expected legacy columns and row projections")
                columns = view["columns"]
                if (
                    not isinstance(columns, list)
                    or not columns
                    or any(not isinstance(column, str) or not column for column in columns)
                    or len(set(columns)) != len(columns)
                ):
                    raise ValueError(f"{name}: legacy header must contain distinct columns")
                write_tsv(stage / f"{name}.tsv", _view_rows(columns, view["rows"], rows.values()), columns)
            for name, reference in passthrough.items():
                raw = Path(reference["path"]).read_bytes()
                if _sha(raw) != reference["sha256"]:
                    raise ValueError(f"{name}: retained compatibility input digest differs")
                (stage / f"{name}.tsv").write_bytes(raw)
            states = {**skipped, **dict.fromkeys([*views, *passthrough], COMPLETED)}
            write_status(stage / "status.json", COMPLETED, tables=states)
        for name in names:
            if not name.endswith(".json"):
                (stage / name).replace(outdir / name)
        for name in names:
            if name.endswith(".json"):
                (stage / name).replace(outdir / name)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--samples", type=json.loads, required=True)
    parser.add_argument("--products", type=Path, required=True)
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--legacy", type=Path)
    args = parser.parse_args(argv)
    merge_sample_features(
        args.samples,
        read_json(args.products),
        args.outdir,
        legacy=read_json(args.legacy) if args.legacy else None,
    )


if __name__ == "__main__":
    main()
