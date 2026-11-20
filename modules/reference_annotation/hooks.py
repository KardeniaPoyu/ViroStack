"""Resolve the saved taxonomy product through declared file roles."""

from pathlib import Path

from control.config import ConfigError
from control.product_bindings import select_product
from lib.saved_table_receipt import companion_table, saved_table_binding

PROFILE_ROLE = "microbial_taxonomy"
KIND = "status@1"
PROFILE_KIND = "kraken2_taxonomy"


def reference_taxonomy_product(self):
    """Select one receipt, keeping explicit product imports ahead of native copies."""
    candidates = [product for product in self.products(KIND) if PROFILE_ROLE in product.files]
    if not candidates:
        return None
    try:
        selected = self.product(KIND, name=select_product(candidates, KIND).name)
        receipt = Path(selected.files[PROFILE_ROLE])
        if selected.origin == "imported":
            table, _ = saved_table_binding(receipt, PROFILE_KIND)
            path = self.data_path(str(table))
        else:
            path = str(companion_table(receipt))
        return path, str(receipt)
    except (OSError, TypeError, ValueError) as exc:
        raise ConfigError(str(exc), code="CFG006") from exc
