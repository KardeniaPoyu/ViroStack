"""Bind exact retained files declared beside an available feature product."""

from __future__ import annotations

import json
from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import TYPE_CHECKING

from control.config import ConfigError
from control.modules import describe
from control.product_bindings import condition_matches, select_product
from lib.feature_products import FEATURE_TYPE, name_ok, stable_path

if TYPE_CHECKING:
    from control.config import Context


@dataclass(frozen=True)
class RetainedFeatureInputs:
    files: dict[str, str]
    table: str
    status: str

    @property
    def dependencies(self) -> tuple[str, str]:
        return self.table, self.status

    def json_binding(self) -> str:
        return json.dumps({"files": self.files, "table": self.table, "status": self.status}, sort_keys=True)


def _files(manifest, namespace, capability, product, settings, module):
    retained = manifest.get(namespace, {})
    if not isinstance(retained, dict):
        raise ValueError(f"{namespace} must be keyed by capability")
    if capability not in retained:
        return None
    contract = retained[capability]
    keys = {"product", "files"}
    if (
        not isinstance(contract, dict)
        or set(contract) not in (keys, keys | {"when"})
        or not name_ok(contract["product"])
        or not isinstance(contract["files"], dict)
        or not contract["files"]
        or not all(map(name_ok, contract["files"]))
    ):
        raise ValueError(f"Invalid retained feature input declaration for {capability}")
    if contract["product"] != product:
        return None
    if "when" in contract:
        condition = contract["when"]
        if (
            not isinstance(condition, dict)
            or set(condition) not in ({"setting", "equals"}, {"setting", "contains"})
            or not isinstance(condition["setting"], str)
        ):
            raise ValueError(f"Invalid retained product condition for {capability}")
        if not condition_matches(condition, settings, module):
            return None
    return {role: stable_path(path, relative=True) for role, path in contract["files"].items()}


def bind_retained_product(
    ctx: Context, kind: str, capability: str, roles: Sequence[str]
) -> RetainedFeatureInputs:
    """Select one native provider with the declared retained file roles."""
    namespace = "retained_feature_inputs" if kind == FEATURE_TYPE else "retained_product_inputs"
    candidates, files = [], {}
    manifests = {}
    try:
        for product in ctx.products(kind):
            if product.origin != "this_run":
                continue
            module, _, name = product.name.partition(".")
            if module not in manifests:
                manifests[module] = describe(Path(ctx.repo) / "modules" / module)
            bound = _files(
                manifests[module], namespace, capability, name, getattr(ctx, "module", None), module
            )
            if bound is not None and set(roles) <= bound.keys():
                candidates.append(product)
                files[product.name] = {role: ctx.result(module, bound[role]) for role in roles}
        if not candidates:
            raise ValueError(
                f"No provider of {kind} declares retained {capability} files; supply an explicit table"
            )
        product = ctx.product(kind, name=select_product(candidates, kind).name)
        saved = files[product.name]
        if len(set((*saved.values(), *product.files.values()))) != len(saved) + len(product.files):
            raise ValueError(f"{product.name}: retained and feature files must be distinct")
        return RetainedFeatureInputs(saved, product.files["table"], product.files["status"])
    except (KeyError, OSError, TypeError, ValueError) as exc:
        raise ConfigError(str(exc), code="CFG006") from exc


def bind_retained_feature(ctx: Context, capability: str, roles: Sequence[str]) -> RetainedFeatureInputs:
    return bind_retained_product(ctx, FEATURE_TYPE, capability, roles)
