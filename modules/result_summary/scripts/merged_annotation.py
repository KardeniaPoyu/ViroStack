"""Join declared features once and render their compatibility annotation."""

from compatibility_history import build_history
from compatibility_view import write_annotation
from merge_features import catalog_sizes, merge_features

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
