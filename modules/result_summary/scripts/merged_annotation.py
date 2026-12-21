"""Join declared features once and render their compatibility annotation."""

from compatibility_history import build_history
from compatibility_view import write_annotation
from merge_features import SOURCE_HEADERS, catalog_sizes, merge_features

from lib.feature_products import retained_feature_fields
from lib.tables import read_tsv


def merge_declared_features(catalog, products, stage, results):
    return merge_features(
        catalog,
        products,
        stage,
        results=results,
        sources_name="feature_sources.tsv",
        status_name="feature_status.json",
    )


def legacy_feature_metadata(explicit, provenance):
    """Feature columns and source rows of explicitly selected products, as the summary status lists them."""
    by_name = {item["source"]: item for item in provenance}
    columns, sources = [], []
    for name, spec in explicit.items():
        receipt = by_name[name]
        fields = retained_feature_fields(spec["fields"], receipt)
        prefix = name.replace(".", "__")
        columns.extend(
            {"source": name, "column": f"{prefix}__{field}", **metadata} for field, metadata in fields.items()
        )
        sources.append({key: receipt[key] for key in SOURCE_HEADERS})
    return columns, sources


def write_merged_annotation(catalog, products, stage, provenance, history, output, *, sizes=None):
    _, rows = read_tsv(stage / "features.tsv", ("votu",))
    _, columns = read_tsv(stage / "features.columns.tsv", ("column",))
    if "emitter_order" in history:
        history = build_history(
            rows,
            columns,
            products,
            provenance,
            emitter_order=history["emitter_order"],
            source_roles=history.get("source_roles"),
            passthrough=history.get("passthrough"),
            states=history.get("states"),
        )
    aliases = {**history.get("aliases", {}), "catalog.length": "length"}
    columns.append({"column": "catalog.length"})
    lengths = catalog_sizes(catalog) if sizes is None else sizes
    for row in rows:
        row["catalog.length"] = str(lengths[row["votu"]])
    write_annotation(
        output,
        rows,
        columns,
        states=history["states"],
        extras=history["extras"],
        aliases=aliases,
        passthrough=history.get("passthrough"),
    )
    return history["states"]
