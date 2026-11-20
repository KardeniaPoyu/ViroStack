"""Translate legacy import keys into versioned data kinds and named file roles."""

from pathlib import Path

import yaml


_REGISTRY_PATH = Path(__file__).resolve().parents[3] / "config" / "import-products.yaml"
_REGISTRY = yaml.safe_load(_REGISTRY_PATH.read_text(encoding="utf-8"))


def product_key(binding):
    return binding["kind"], binding["role"]


ROLE_DECLARATIONS = _REGISTRY["run_roles"]
RUN_ROLES = tuple(ROLE_DECLARATIONS)
KEY_BY_ALIAS = {alias: product_key(binding) for alias, binding in ROLE_DECLARATIONS.items()}
ALIAS_BY_KEY = {key: alias for alias, key in KEY_BY_ALIAS.items()}
MATRIX_ROLES = tuple(alias for alias, (kind, _) in KEY_BY_ALIAS.items() if kind == "abundance_set@1")
MATRIX_FILENAMES = {alias: ROLE_DECLARATIONS[alias]["filename"] for alias in MATRIX_ROLES}
CATALOG_ROLE = ALIAS_BY_KEY["votu_catalog@1", "representative_sequences"]
MEMBER_ROLE = ALIAS_BY_KEY["votu_catalog@1", "members"]
CLUSTER_ROLE = ALIAS_BY_KEY["votu_catalog@1", "clusters"]
TPM_ROLE = ALIAS_BY_KEY["abundance_set@1", "tpm"]
RECIPE_BINDINGS = _REGISTRY["recipe"]
LAYOUT_BINDINGS = _REGISTRY["layout"]


def by_kind_role(values):
    """Index known legacy aliases by (versioned kind, role), without changing file values."""
    return {KEY_BY_ALIAS[alias]: value for alias, value in values.items() if alias in KEY_BY_ALIAS}
