"""Assemble typed features and their compatibility views without method-specific logic."""

import argparse
import csv
import json
import sys
import tempfile
from pathlib import Path

from compatibility_view import LAYOUT
from merge_features import catalog_sizes
from merged_annotation import merge_declared_features, write_merged_annotation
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
from lib.states import COMPLETED, DISABLED, EMPTY_CANDIDATES, public_state  # noqa: E402

SOURCE_FIELDS = ("source", "state", "path", "origin")


def write_compatibility_tsv(path, rows, fields):
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def legacy_source_rows(history, bound, states):
    if "sources" in history:
        return history["sources"]
    native = history.get("native_source_paths", {})
    matrices = bound.paths if bound else {}
    if native.keys() & matrices.keys() or not native.keys() <= states.keys():
        raise ValueError("Retained source paths must match distinct recorded source states")
    rows = []
    for name in read_json(LAYOUT)["legacy_sources"]:
        if name in matrices:
            state, path, origin = COMPLETED, matrices[name], bound.origin
        elif name in native:
            state, path, origin = states[name], native[name], "this_run"
        else:
            state, path, origin = DISABLED, "", ""
        rows.append({"source": name, "state": state, "path": str(path), "origin": origin})
    return rows


def legacy_status(size, bound, metadata):
    # Preserve the original insertion order and public vocabulary of the compatibility record.
    receipt = {
        "output_schema_version": 1,
        "state": COMPLETED if size else EMPTY_CANDIDATES,
        "catalog_sequences": size,
    }
    if "taxonomy_policy" in metadata:
        receipt["taxonomy_policy"] = metadata["taxonomy_policy"]
    receipt.update(
        abundance=COMPLETED if bound else DISABLED,
        abundance_origin=bound.origin if bound else "",
        abundance_policy=bound.legacy_policy if bound else "",
    )
    if receipt["abundance_origin"] == "imported":
        receipt["abundance_set_identity"] = "unverified"
    if "feature_columns" in metadata:
        receipt["feature_columns"] = metadata["feature_columns"]
    receipt.update({branch: public_state(metadata.get(branch, DISABLED)) for branch in ("lifestyle", "host")})
    return receipt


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
            stage / "sources.tsv", legacy_source_rows(history, bound, states), SOURCE_FIELDS
        )
        receipt = legacy_status(len(sizes), bound, history.get("status", {}))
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
