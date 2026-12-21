"""Connect existing feature and abundance tables to the legacy lifestyle calculation."""

import argparse
import json
import sys
import tempfile
from pathlib import Path

from build import LIFESTYLE_FIELDS, LIFESTYLE_SUMMARY_FIELDS, summarize_lifestyle, write_tsv

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / "workflow/scripts"))

from lib.contracts import inside, read_json, read_product, schema_registry, validate_product  # noqa: E402
from lib.fasta import read_fasta  # noqa: E402
from lib.feature_products import load_features  # noqa: E402
from lib.states import COMPLETED, DISABLED, EMPTY_CANDIDATES, public_state, read_state, write_status  # noqa: E402
from lib.tables import read_tsv  # noqa: E402


def legacy_inputs(annotation, abundance, status=None):
    fields, annotation_rows = read_tsv(annotation, ["votu"])
    _, abundance_rows = read_tsv(abundance, ["votu", "tpm"])
    states = {public_state(row["phabox_state"]) for row in annotation_rows if row.get("phabox_state")}
    if len(states) > 1:
        raise ValueError("Legacy annotation carries inconsistent lifestyle source states")
    if status is not None:
        state = read_state(status)
        if states and state not in states:
            raise ValueError("Legacy annotation and lifestyle status disagree")
    else:
        state = next(iter(states), COMPLETED if "phabox_lifestyle" in fields else DISABLED)
    return annotation_rows, abundance_rows, state


def typed_inputs(catalog, feature_spec, abundance_set):
    if not isinstance(feature_spec, dict) or len(feature_spec) != 1:
        raise ValueError("Select exactly one declared lifestyle feature product")
    schemas = schema_registry(REPO / "schemas")
    if catalog.suffix == ".json":
        catalog_rows, _ = read_product(catalog, schemas["votu_catalog@1"])
        sequence_file = inside(catalog.parent, read_json(catalog)["files"]["sequence_file"])
    else:
        # A run whose catalog is an input FASTA has no catalog product: its records are the axis.
        sequence_file = catalog
        catalog_rows = {"representatives": [{"votu": name} for name, _ in read_fasta(catalog)]}
    ids = {row["votu"] for row in catalog_rows["representatives"]}
    matrix_rows = validate_product(
        abundance_set, schemas["abundance_set@1"], references={"votu_catalog@1": catalog_rows}
    )["tpm"]
    if {row["vOTU"] for row in matrix_rows} != ids:
        raise ValueError("Abundance and lifestyle catalog axes differ")
    samples = read_json(abundance_set)["metadata"]["sample_ids"]
    abundance_rows = [
        {"sample_id": sample, "votu": row["vOTU"], "tpm": row[sample]}
        for row in matrix_rows
        for sample in samples
    ]
    records, columns, sources = load_features(feature_spec, sequence_file, ids)
    labels = [
        column["column"]
        for column in columns
        if column.get("compatibility_name") == "phabox_lifestyle" and column["type"] == "string"
    ]
    if len(labels) != 1:
        raise ValueError("Selected feature must declare one string compatibility field phabox_lifestyle")
    annotation = [
        {"votu": votu, "phabox_lifestyle": records.get(votu, {}).get(labels[0])} for votu in sorted(ids)
    ]
    return annotation, abundance_rows, sources[0]["state"]


def publish(annotation, abundance, source_state, outdir):
    """Publish the same two tables as the compatibility branch and a typed status."""
    outdir.mkdir(parents=True, exist_ok=True)
    selected = source_state != DISABLED
    ready = selected and bool(annotation) and bool(abundance)
    with tempfile.TemporaryDirectory(prefix=".lifestyle-", dir=outdir) as temp:
        stage = Path(temp)
        if ready:
            summarize_lifestyle(annotation, abundance, stage)
        else:
            write_tsv(stage / "lifestyle_by_sample.tsv", [], LIFESTYLE_FIELDS)
            write_tsv(stage / "lifestyle_summary.tsv", [], LIFESTYLE_SUMMARY_FIELDS)
        state = COMPLETED if ready else EMPTY_CANDIDATES if selected else DISABLED
        write_status(stage / "status.json", state, origin="this_run", source_state=source_state)
        for name in ("lifestyle_by_sample.tsv", "lifestyle_summary.tsv", "status.json"):
            (stage / name).replace(outdir / name)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("annotation", "abundance", "source-status", "catalog", "abundance-set"):
        parser.add_argument(f"--{name}", type=Path)
    parser.add_argument("--features", type=json.loads)
    parser.add_argument("--outdir", type=Path, required=True)
    args = parser.parse_args()
    legacy = (args.annotation, args.abundance)
    typed = (args.catalog, args.features, args.abundance_set)
    if all(legacy) and not any(typed):
        data = legacy_inputs(*legacy, args.source_status)
    elif all(typed) and not any(legacy) and not args.source_status:
        data = typed_inputs(*typed)
    else:
        parser.error(
            "Choose a legacy annotation and abundance pair or the catalog, features and abundance-set products"
        )
    publish(*data, args.outdir)


if __name__ == "__main__":
    main()
