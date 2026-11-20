"""Render the historical layout through the same typed merge as ordinary summaries."""

import tempfile
from pathlib import Path

from compatibility_history import build_history
from compatibility_view import write_annotation
from merge_features import catalog_sizes, merge_features
from retained_projection_inputs import project_retained_inputs

from lib.tables import read_tsv


def write_retained_annotation(catalog, output, observations, states, *, explicit, legacy_columns, results):
    output = Path(output)
    prefix = "retained"
    unavailable = {name.partition(".")[0] for name in explicit}
    while prefix in unavailable:
        prefix += "_source"
    reported = {
        f"{prefix}.{name}": {votu: cells for votu, cells in records.items() if cells}
        for name, records in observations.items()
    }
    reported = {name: records for name, records in reported.items() if records}
    recorded_states = {name: states.get(name.partition(".")[2], "completed") for name in reported}
    passthrough = {item["column"].replace("__", "."): item["column"] for item in legacy_columns}

    with tempfile.TemporaryDirectory(prefix=".retained-views-", dir=output.parent) as root:
        folder = Path(root)
        retained = project_retained_inputs(catalog, folder / "inputs", reported, recorded_states)
        specifications = {**explicit, **retained}
        merged = folder / "merged"
        source_records = merge_features(catalog, specifications, merged, results=results)
        _, rows = read_tsv(merged / "features.tsv", ("votu",))
        _, fields = read_tsv(merged / "features.columns.tsv", ("column",))
        history = build_history(
            rows,
            fields,
            specifications,
            source_records,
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
