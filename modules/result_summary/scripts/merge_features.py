"""Merge checked feature tables on representative ID and record their provenance."""

import argparse
import hashlib
import json
from pathlib import Path
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "workflow/scripts"))
from lib.catalog_input import verified_catalog  # noqa: E402
from lib.content_hash import file_sha256  # noqa: E402
from lib.fasta import read_fasta  # noqa: E402
from lib.feature_products import feature_spec, load_features, retained_feature_fields  # noqa: E402
from lib.states import COMPLETED, EMPTY_CANDIDATES, public_state, write_status  # noqa: E402
from lib.tables import write_tsv  # noqa: E402

COLUMN_HEADERS = ("column", "type", "unit", "source_module", "description")
SOURCE_HEADERS = ("source", "state", "path", "origin")


def unique_object(pairs):
    result = {}
    for key, value in pairs:
        if key in result:
            raise ValueError(f"Duplicate JSON key {key!r}")
        result[key] = value
    return result


def snapshots(specifications):
    """Read validated declarations in canonical order and pin their receipt bytes."""
    if not isinstance(specifications, dict) or any(not isinstance(name, str) for name in specifications):
        raise ValueError("Feature products must be keyed by qualified names")
    products, receipts = {}, {}
    for name, raw in sorted(specifications.items()):
        spec = feature_spec(raw)
        spec["fields"] = dict(sorted(spec["fields"].items()))
        data = Path(spec["status"]).read_bytes()
        receipts[name] = (hashlib.sha256(data).hexdigest(), json.loads(data, object_pairs_hook=unique_object))
        products[name] = spec
    return products, receipts


def source_provenance(sources, specs, receipts, ids, records):
    rows = []
    for source in sources:
        name = source["source"]
        spec = specs[name]
        digest, receipt = receipts[name]
        if file_sha256(spec["status"]) != digest:
            raise ValueError(f"{name}: feature receipt changed during the merge")
        source_state = receipt.get("source_state", source["state"])
        if not isinstance(source_state, str):
            raise ValueError(f"{name}: invalid recorded source state")
        evidence = {
            **source,
            "source_state": public_state(source_state),
            "status_path": spec["status"],
            "status_sha256": digest,
            "table_sha256": receipt["table_sha256"],
            "catalog_sha256": receipt["catalog_sha256"],
        }
        fields = retained_feature_fields(spec["fields"], receipt)
        if "retained_feature_columns" in receipt:
            evidence["retained_feature_columns"] = receipt["retained_feature_columns"]
        if "observed_fields" in receipt:
            observed = receipt["observed_fields"]
            if not isinstance(observed, dict) or not observed.keys() <= ids:
                raise ValueError(f"{name}: observed fields must be keyed by catalog IDs")
            prefix = name.replace(".", "__") + "__"
            for votu, observed_names in observed.items():
                if (
                    not any(column.startswith(prefix) for column in records.get(votu, {}))
                    or not isinstance(observed_names, list)
                    or any(not isinstance(field, str) or field not in fields for field in observed_names)
                    or len(observed_names) != len(set(observed_names))
                ):
                    raise ValueError(f"{name}: invalid observed fields for {votu!r}")
            evidence["observed_fields"] = observed
        rows.append(evidence)
    return rows


def output_names(sources_name, status_name):
    names = ("features.tsv", "features.columns.tsv", sources_name, status_name)
    if any(
        not isinstance(name, str)
        or not name
        or Path(name).name != name
        or name in {".", ".."}
        or any(char in name for char in "\\\x00\n\r")
        for name in names
    ):
        raise ValueError("Feature merge output names must be individual filenames")
    if len(set(names)) != len(names):
        raise ValueError("Feature merge output names must be distinct")
    return names


def catalog_sizes(catalog):
    sizes = {}
    for name, sequence in read_fasta(catalog):
        if name in sizes:
            raise ValueError(f"{catalog}: duplicate representative identifier {name!r}")
        if not sequence:
            raise ValueError(f"{catalog}: empty sequence for representative {name!r}")
        sizes[name] = len(sequence)
    return sizes


def merge_features(
    catalog, specifications, outdir, *, results=None, sources_name="sources.tsv", status_name="status.json"
):
    """Publish a representative matrix of named columns without interpreting values."""
    catalog, outdir = Path(catalog), Path(outdir)
    names = output_names(sources_name, status_name)
    products, receipts = snapshots(specifications)
    inputs = {
        catalog.resolve(),
        *(Path(spec[key]).resolve() for spec in products.values() for key in ("table", "status")),
    }
    if any((outdir / name).resolve() in inputs for name in names):
        raise ValueError("Feature merge cannot overwrite its inputs")
    if any((outdir / name).is_dir() for name in names):
        raise ValueError("Feature merge outputs must be files, not directories")

    catalog_digest = file_sha256(catalog)
    ids = set(catalog_sizes(catalog))
    records, fields, sources = load_features(
        products, catalog, ids, results=Path(results) if results else None
    )
    provenance = source_provenance(sources, products, receipts, ids, records)
    fields.sort(key=lambda field: (field["source"], field["column"]))
    if file_sha256(catalog) != catalog_digest:
        raise ValueError(f"{catalog}: catalog changed during the feature merge")

    # The compatibility loader uses double underscores between individually checked ID segments.
    # The generic table uses the same identities with dots and no aliasing between producers.
    columns = {field["column"]: field["column"].replace("__", ".") for field in fields}
    descriptors = [
        {
            "column": columns[field["column"]],
            "type": field["type"],
            "unit": field["unit"],
            "source_module": field["source"].partition(".")[0],
            "description": field.get("description", ""),
        }
        for field in fields
    ]
    rows = (
        {"votu": ident, **{columns[key]: value for key, value in records.get(ident, {}).items()}}
        for ident in sorted(ids)
    )
    outdir.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".feature-merge-", dir=outdir) as temporary:
        stage = Path(temporary)
        table, dictionary, sources_file, status = (stage / name for name in names)
        write_tsv(table, rows, ("votu", *columns.values()))
        write_tsv(dictionary, descriptors, COLUMN_HEADERS)
        write_tsv(sources_file, sources, SOURCE_HEADERS)
        write_status(
            status,
            COMPLETED if ids else EMPTY_CANDIDATES,
            origin="this_run",
            representatives=len(ids),
            catalog_sha256=catalog_digest,
            table_sha256=file_sha256(table),
            columns_sha256=file_sha256(dictionary),
            sources_sha256=file_sha256(sources_file),
            feature_sources=provenance,
        )
        # Publish the receipt last, after every file it identifies is in place.
        for name in names:
            (stage / name).replace(outdir / name)
    return provenance


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--catalog", type=Path, required=True)
    parser.add_argument("--catalog-manifest", type=Path)
    parser.add_argument(
        "--products", type=lambda value: json.loads(value, object_pairs_hook=unique_object), required=True
    )
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--results", type=Path)
    parser.add_argument("--sources-name", default="sources.tsv")
    parser.add_argument("--status-name", default="status.json")
    args = parser.parse_args()
    merge_features(
        verified_catalog(args.catalog, manifest=args.catalog_manifest),
        args.products,
        args.outdir,
        results=args.results,
        sources_name=args.sources_name,
        status_name=args.status_name,
    )


if __name__ == "__main__":
    main()
