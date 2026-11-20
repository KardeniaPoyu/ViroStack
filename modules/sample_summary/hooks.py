"""Bind declared sample feature products for the sample summary."""

import json

from control.config import ConfigError

KIND = "sample_features@1"


def sample_summary_bindings(self, tables):
    """Return immutable job bindings and any available historical table views."""
    products = {}
    for declared in self.products(KIND):
        product = self.product(KIND, name=declared.name)
        if set(product.files) != {"table", "status"}:
            raise ConfigError(f"{product.name}: {KIND} needs table and status roles", code="CFG006")
        products[product.name] = {"type": KIND, "origin": product.origin, "files": dict(product.files)}
    if not products:
        return {}, {}

    path = self.repo / "modules/sample_summary/legacy-views.json"
    layouts = json.loads(path.read_text())
    views = {}
    for name in tables:
        if name not in layouts or layouts[name]["product"] not in products:
            continue
        layout = layouts[name]
        product = layout["product"]
        rows = [
            {
                **row,
                **(
                    {"entries": {**row["entries"], "field": f"{product}.{row['entries']['field']}"}}
                    if "entries" in row
                    else {}
                ),
                "fields": {
                    column: field if field == "sample_id" else f"{product}.{field}"
                    for column, field in row["fields"].items()
                },
            }
            for row in layout["rows"]
        ]
        views[name] = {"columns": layout["columns"], "rows": rows}
    return products, views
