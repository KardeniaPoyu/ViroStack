"""Bind declared sample feature products for the sample summary."""

import json

from control.config import ConfigError
from control.modules import describe
from control.product_bindings import select_product
from lib.feature_products import stable_path

KIND = "sample_features@1"
CATALOG = "votu_catalog@1"


def _view_providers(context, kind, names):
    providers = {}
    for product in context.products(kind):
        if product.origin != "this_run":
            continue
        owner, _, name = product.name.partition(".")
        module = describe(context.repo / "modules" / owner)
        views = module.get("sample_summary_views", {})
        if not isinstance(views, dict):
            raise ConfigError(f"{owner}: sample_summary_views must be a mapping", code="CFG006")
        for view in names & views.keys():
            descriptor = views[view]
            keys = {"product", "status"} if kind == CATALOG else {"product"}
            if not isinstance(descriptor, dict) or set(descriptor) != keys:
                raise ConfigError(f"{owner}: invalid sample summary view {view}", code="CFG006")
            if descriptor["product"] == name:
                providers.setdefault(view, []).append((product, descriptor))
    return providers


def sample_summary_catalog(self):
    """Select the declared catalog aggregate without depending on a module name."""
    candidates = _view_providers(self, CATALOG, {"catalog"}).get("catalog", [])
    if not candidates:
        return {}
    try:
        chosen = select_product([product for product, _ in candidates], CATALOG)
        descriptor = next(descriptor for product, descriptor in candidates if product.name == chosen.name)
        bound = self.product(CATALOG, name=chosen.name)
        owner = chosen.name.partition(".")[0]
        return {
            "sequence_file": bound.files["sequence_file"],
            "clusters": bound.files["clusters"],
            "status": self.result(owner, stable_path(descriptor["status"], relative=True)),
        }
    except (KeyError, ValueError) as exc:
        raise ConfigError(str(exc), code="CFG006") from exc


def sample_summary_bindings(self, tables=None):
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
    requested = layouts.keys() if tables is None else set(tables)
    providers = _view_providers(self, KIND, requested & layouts.keys())
    views = {}
    for name, layout in layouts.items():
        if name not in providers:
            continue
        try:
            product = select_product([product for product, _ in providers[name]], KIND).name
        except ValueError as exc:
            raise ConfigError(str(exc), code="CFG006") from exc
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
