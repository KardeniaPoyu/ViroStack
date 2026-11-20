"""Publish retained observations and their compatibility view from one feature merge."""

import tempfile
from pathlib import Path

from compatibility_history import build_history
from compatibility_view import write_annotation
from merge_features import SOURCE_HEADERS, catalog_sizes, merge_features
from retained_projection_inputs import project_retained_inputs

from lib.atomic_json import atomic_json
from lib.feature_products import retained_feature_fields
from lib.tables import read_tsv

NORMALIZED = "retained_inputs"
PRIMARY = (
    "features.tsv",
    "features.columns.tsv",
    "feature_sources.tsv",
    "feature_status.json",
)


def _projection_groups(observations, states, products):
    groups, source_states = {}, {}
    for source, observations_by_id in observations.items():
        rows = {votu: cells for votu, cells in observations_by_id.items() if cells}
        if not rows:
            continue
        name = f"result_summary.{source}"
        while name in products or name in groups:
            name += "_retained"
        groups[name] = rows
        source_states[name] = states.get(source, "completed")
    return groups, source_states


def _legacy_feature_metadata(explicit, provenance):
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


def write_retained_annotation(
    catalog,
    output,
    observations,
    states,
    *,
    explicit,
    results,
    planned=None,
    binding=None,
):
    """Keep the historical eight-file view and optionally publish its common feature merge."""
    output = Path(output)
    primary = planned is not None
    if not isinstance(explicit, dict) or (primary and not isinstance(planned, dict)):
        raise ValueError("Feature products must be keyed by qualified names")
    planned = {} if planned is None else planned
    for name in explicit.keys() & planned.keys():
        if explicit[name] != planned[name]:
            raise ValueError(f"Conflicting sources for {name}")
    products = {**explicit, **planned}
    groups, source_states = _projection_groups(observations, states, products)

    with tempfile.TemporaryDirectory(prefix=".retained-views-", dir=output.parent) as root:
        folder = Path(root)
        normalized = output.parent / NORMALIZED if primary else folder / NORMALIZED
        if primary:
            protected = {
                Path(catalog).resolve(),
                *(Path(path).resolve() for path in binding.dependencies),
                *(Path(spec[key]).resolve() for spec in products.values() for key in ("table", "status")),
            }
            if normalized.is_symlink() or any(
                path.is_relative_to(normalized.resolve()) for path in protected
            ):
                raise ValueError("Retained projection would overwrite its input directory")
            if any((output.parent / name).resolve() in protected for name in (*PRIMARY, output.name)):
                raise ValueError("Combined summary would overwrite a bound input")
            normalized.mkdir(parents=True, exist_ok=True)
        retained = project_retained_inputs(catalog, normalized, groups, source_states)
        specifications = {**products, **retained}
        merged = folder / "merged"
        provenance = merge_features(
            catalog,
            specifications,
            merged,
            results=results,
            sources_name="feature_sources.tsv",
            status_name="feature_status.json",
        )
        legacy_columns, legacy_sources = _legacy_feature_metadata(explicit, provenance)
        passthrough = {item["column"].replace("__", "."): item["column"] for item in legacy_columns}
        _, rows = read_tsv(merged / "features.tsv", ("votu",))
        _, fields = read_tsv(merged / "features.columns.tsv", ("column",))
        history = build_history(
            rows,
            fields,
            specifications,
            provenance,
            emitter_order=list(retained),
            passthrough=passthrough,
            states=states,
        )
        lengths = catalog_sizes(catalog)
        for row in rows:
            row["catalog.length"] = str(lengths[row["votu"]])
        fields.append({"column": "catalog.length"})
        history["aliases"]["catalog.length"] = "length"
        write_annotation(output, rows, fields, **history)
        if primary:
            atomic_json(
                normalized / "manifest.json",
                {
                    "schema_version": 1,
                    "sources": binding.sources,
                    "producer_statuses": binding.statuses,
                    "native_readers": sorted(binding.named),
                    "bundles": sorted(binding.bundles),
                    "abundance_status": binding.abundance_status,
                    "abundance_markers": binding.abundance_markers,
                    "products": retained,
                },
            )
            for name in PRIMARY:
                (merged / name).replace(output.parent / name)
    return legacy_columns, legacy_sources
