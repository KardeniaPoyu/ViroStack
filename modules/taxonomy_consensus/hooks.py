"""Select taxonomy inputs by their declared compatibility columns."""

from control.config import ConfigError
from control.module_hooks import load_hooks
from control.product_bindings import select_product

FEATURE_KIND = "votu_features@1"
CATALOG_KIND = "votu_catalog@1"
RANKS = ("realm", "kingdom", "phylum", "class", "order", "family", "genus")
SOURCE_COLUMNS = (
    {f"genomad_{rank}" for rank in RANKS},
    {f"phabox_{rank}" for rank in RANKS},
    {"imgvr_uvig", "imgvr_pident", "imgvr_qcov", "imgvr_lineage"},
)


def _compatibility_columns(product, allowed):
    pairs = [
        (spec.get("compatibility_name", column), column)
        for column, spec in product.fields.items()
        if spec.get("compatibility_name", column) in allowed
    ]
    columns = dict(pairs)
    if len(columns) != len(pairs):
        raise ConfigError(f"{product.name} repeats a taxonomy compatibility column", code="CFG006")
    return columns


def taxonomy_feature_inputs(self):
    """Use each source's selected table as a unit so imports cannot mix native fields."""
    products = self.products(FEATURE_KIND)
    selected, bindings = {}, {}
    for allowed in SOURCE_COLUMNS:
        matches = [item for item in products if _compatibility_columns(item, allowed)]
        if not matches:
            continue
        try:
            candidate = select_product(matches, FEATURE_KIND)
        except ValueError as exc:
            raise ConfigError(str(exc), code="CFG006") from exc
        product = self.product(FEATURE_KIND, name=candidate.name)
        selected[product.name] = {"type": FEATURE_KIND, **product.files, "fields": product.fields}
        prefix = product.name.replace(".", "__")
        for alias, column in _compatibility_columns(product, allowed).items():
            bindings[alias] = f"{prefix}__{column}"
    if not selected:
        raise ConfigError(
            "taxonomy_consensus needs a feature product with declared classification columns",
            code="CFG015",
        )
    return selected, bindings


def taxonomy_policy(self):
    """Read the policy independently of whether the standalone step runs."""
    policy = self.module("taxonomy_consensus")["policy"]
    module = load_hooks(self.repo / "modules/taxonomy_consensus/scripts/policies.py")
    if policy not in module.TAXONOMY_POLICIES:
        raise ConfigError(
            f"taxonomy_consensus.policy must be one of {', '.join(module.TAXONOMY_POLICIES)}", code="CFG006"
        )
    return policy


def taxonomy_thresholds(self):
    """IMG/VR identity and query coverage (percent) of the taxonomy rule, whether or not this step runs.

    The only owner of these thresholds: the summary's consensus columns, the IMG/VR feature projection
    and the IMG/VR comparison read them here (owner decision 2026-12-21)."""
    settings = self.module("taxonomy_consensus")
    values = settings["imgvr_identity_percent"], settings["imgvr_query_coverage_percent"]
    if any(
        isinstance(value, bool) or not isinstance(value, (int, float)) or not 0 < value <= 100
        for value in values
    ):
        raise ConfigError(
            "taxonomy_consensus.imgvr_identity_percent and imgvr_query_coverage_percent must be in (0,100]",
            code="CFG006",
        )
    return values


def taxonomy_catalog_input(self):
    """Prefer the declared catalog, while retaining the earlier catalog-only input."""
    if not self.products(CATALOG_KIND):
        return "--catalog", self.catalog()
    product = self.product(CATALOG_KIND)
    if "sequence_file" in product.files:
        return "--catalog", product.files["sequence_file"]
    return "--catalog-manifest", product.files["manifest"]
