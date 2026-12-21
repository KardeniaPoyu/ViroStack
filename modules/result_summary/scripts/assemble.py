"""Assemble typed features and their compatibility views without method-specific logic."""

import argparse
import json
import sys
import tempfile
from pathlib import Path

from compatibility_view import (
    LAYOUT,
    SOURCE_FIELDS,
    legacy_source_rows,
    legacy_status,
    write_compatibility_tsv,
)
from merge_features import catalog_sizes
from merged_annotation import legacy_feature_metadata, merge_declared_features, write_merged_annotation
from publish_summary_reports import publish_handoff, validate_handoff

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "workflow/scripts"))
from lib.abundance_table import (
    ABUNDANCE_FIELDS,
    abundance_rows,
    verify_abundance_table,
    write_abundance_table,
)  # noqa: E402
from lib.catalog_input import verified_catalog  # noqa: E402
from lib.contracts import read_json  # noqa: E402


def summary_source_rows(history, bound, states):
    if "sources" in history:
        return history["sources"]
    native = history.get("native_source_paths", {})
    references = history.get("imported_source_paths", {})
    matrices = bound.paths if bound else {}
    if native.keys() & matrices.keys() or not native.keys() <= states.keys():
        raise ValueError("Retained source paths must match distinct recorded source states")
    layout = read_json(LAYOUT)
    if not references.keys() <= set(layout["source_imports"]) or references.keys() & native.keys():
        raise ValueError("Only reference tables can be imported next to this run's typed sources")
    return legacy_source_rows(
        layout,
        {**native, **references},
        {name: states[name] for name in native},
        {name: "imported" if name in history.get("imported_origins", ()) else "this_run" for name in native},
        matrices,
        bound.origin if bound else "",
    )


def write_summary(
    catalog,
    products,
    history,
    outdir,
    *,
    abundance=None,
    metadata=None,
    results=None,
    input_files=(),
    published_abundance=False,
    report_handoff=None,
    annotation_only=False,
):
    catalog, outdir = Path(catalog), Path(outdir)
    sizes = catalog_sizes(catalog)
    if report_handoff is not None:
        validate_handoff(
            report_handoff,
            outdir,
            [
                catalog,
                metadata,
                *input_files,
                *(spec[key] for spec in products.values() for key in ("table", "status")),
                (abundance or {}).get("manifest"),
                *((abundance or {}).get("files") or {}).values(),
            ],
        )
    outdir.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".typed-summary-", dir=outdir) as temporary:
        stage = Path(temporary)
        provenance = merge_declared_features(catalog, products, stage, results)
        explicit = {name: products[name] for name in history.get("explicit_products", ())}
        feature_columns, feature_sources = legacy_feature_metadata(explicit, provenance)
        if explicit:
            # Explicitly selected products keep their columns in the view, named module__product__field.
            history = {
                **history,
                "passthrough": {
                    item["column"].replace("__", "."): item["column"] for item in feature_columns
                },
                "status": {**history.get("status", {}), "feature_columns": feature_columns},
            }
        states = write_merged_annotation(
            catalog, products, stage, provenance, history, stage / "annotation.tsv", sizes=sizes
        )
        if published_abundance:
            if abundance is None:
                bound = None
                verify_abundance_table(outdir / "abundance.tsv", ABUNDANCE_FIELDS, ())
            else:
                bound, fields, rows = abundance_rows(
                    abundance["manifest"],
                    sizes,
                    metadata=metadata,
                    origin=abundance["origin"],
                    bound_files=abundance.get("files"),
                )
                verify_abundance_table(outdir / "abundance.tsv", fields, rows)
        elif abundance is None:
            write_compatibility_tsv(stage / "abundance.tsv", (), ABUNDANCE_FIELDS)
            bound = None
        else:
            bound = write_abundance_table(
                abundance["manifest"],
                sizes,
                stage / "abundance.tsv",
                metadata=metadata,
                origin=abundance["origin"],
                bound_files=abundance.get("files"),
            )
        write_compatibility_tsv(
            stage / "sources.tsv",
            [*summary_source_rows(history, bound, states), *feature_sources],
            SOURCE_FIELDS,
        )
        receipt = legacy_status(
            read_json(LAYOUT),
            len(sizes),
            abundance=bound is not None,
            origin=bound.origin if bound else "",
            policy=bound.legacy_policy if bound else "",
            metadata=history.get("status", {}),
        )
        standalone = report_handoff is None and not annotation_only
        if standalone:
            for name, fields in read_json(LAYOUT)["empty_tables"].items():
                write_compatibility_tsv(stage / name, (), fields)
            (stage / "status.json").write_text(json.dumps(receipt, indent=2) + "\n")
        protected = {
            catalog.resolve(),
            *(Path(spec[key]).resolve() for spec in products.values() for key in ("table", "status")),
            *(Path(path).resolve() for path in input_files),
        }
        if metadata:
            protected.add(Path(metadata).resolve())
        if bound:
            protected.update(Path(path).resolve() for path in [abundance["manifest"], *bound.paths.values()])
        if report_handoff is not None:
            validate_handoff(report_handoff, outdir, protected)
        if any((outdir / path.name).resolve() in protected for path in stage.iterdir()):
            raise ValueError("Summary outputs would overwrite a bound input")
        receipts = ("feature_status.json", "status.json") if standalone else ("feature_status.json",)
        for path in sorted(stage.iterdir()):
            if path.name not in receipts:
                path.replace(outdir / path.name)
        for name in receipts:
            (stage / name).replace(outdir / name)
        if report_handoff is not None:
            publish_handoff(report_handoff, outdir, receipt)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("catalog", "outdir"):
        parser.add_argument(f"--{key}", type=Path, required=True)
    for key in ("catalog-manifest", "metadata", "results"):
        parser.add_argument(f"--{key}", type=Path)
    products = parser.add_mutually_exclusive_group(required=True)
    products.add_argument("--products", type=Path)
    products.add_argument("--products-json", type=json.loads)
    history = parser.add_mutually_exclusive_group()
    history.add_argument("--history", type=Path)
    history.add_argument("--history-json", type=json.loads)
    abundance = parser.add_mutually_exclusive_group()
    abundance.add_argument("--abundance", type=Path)
    abundance.add_argument("--abundance-json", type=json.loads)
    parser.add_argument("--published-abundance", action="store_true")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--report-handoff", type=Path)
    mode.add_argument("--annotation-only", action="store_true")
    args = parser.parse_args(argv)
    specifications = read_json(args.products) if args.products else args.products_json
    write_summary(
        verified_catalog(args.catalog, manifest=args.catalog_manifest),
        specifications,
        read_json(args.history)
        if args.history
        else (args.history_json or {"emitter_order": list(specifications)}),
        args.outdir,
        abundance=read_json(args.abundance) if args.abundance else args.abundance_json,
        metadata=args.metadata,
        results=args.results,
        published_abundance=args.published_abundance,
        report_handoff=args.report_handoff,
        annotation_only=args.annotation_only,
        input_files=[
            path for path in (args.products, args.history, args.abundance, args.catalog_manifest) if path
        ],
    )


if __name__ == "__main__":
    main()
