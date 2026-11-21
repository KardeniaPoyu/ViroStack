"""Bind the exact saved inputs used by the descriptive MAG report."""

from control.config import ConfigError
from control.module_hooks import load_hooks
from control.product_bindings import BindingError, select_bundle_for_member
from control.retained_feature_inputs import bind_retained_product, bind_retained_sample_files
from lib.catalog_input import bind_catalog

MAG_SET = "mag_set@1"
MAG_FEATURES = "mag_features@1"
HOST_LINKS = "host_links@1"
ABUNDANCE = "abundance_set@1"
STATUS = "status@1"
ROLES = {
    MAG_SET: ("taxonomy", "mag_abundance"),
    MAG_FEATURES: ("mag_function", "mag_function_status"),
    HOST_LINKS: ("host_evidence",),
    STATUS: ("virus_abundance", "mag_abundance"),
}


def _saved_records(context, kind):
    for product in context.products(kind):
        if product.origin != "imported":
            continue
        if kind == STATUS and len(product.files) == 1:
            yield product, next(iter(product.files.values()))
        elif set(product.files) == {"table", "status"}:
            yield product, product.files["status"]


def _select_saved(context, settings, reader):
    chosen = {}
    bindings = []
    wanted = {role for roles in ROLES.values() for role in roles if not settings.get(role)}
    if settings["mag_function"]:
        wanted.discard("mag_function_status")
    for kind, roles in ROLES.items():
        required = wanted.intersection(roles)
        if not required:
            continue
        for product, status in _saved_records(context, kind):
            artifacts = reader.retained_artifacts(status, required)
            if kind == MAG_FEATURES and "mag_function" not in artifacts:
                continue
            if not artifacts:
                continue
            if duplicates := chosen.keys() & artifacts.keys():
                raise ValueError(f"Multiple saved products provide {', '.join(sorted(duplicates))}")
            selected = context.product(kind, name=product.name)
            bindings.append(
                {
                    "kind": kind,
                    "table": selected.files.get("table") if kind != STATUS else None,
                    "status": status,
                    "artifacts": artifacts,
                }
            )
            for role, files in artifacts.items():
                paths = [context.data_path(record["path"]) for record in files]
                chosen[role] = paths if role == "mag_abundance" else paths[0]
    selected_sets = [item for item in bindings if item["kind"] == MAG_SET]
    if len(selected_sets) > 1:
        raise ValueError("A MAG report needs one saved MAG set")
    if not selected_sets and any(item["kind"] == MAG_FEATURES for item in bindings):
        candidates = list(_saved_records(context, MAG_SET))
        if len(candidates) != 1:
            raise ValueError("Saved MAG features require one matching saved MAG set")
        product, status = candidates[0]
        selected = context.product(MAG_SET, name=product.name)
        bindings.append(
            {"kind": MAG_SET, "table": selected.files["table"], "status": status, "artifacts": {}}
        )
    abundance = None
    if "virus_abundance" in chosen:
        if not any(item.origin == "imported" for item in context.products(ABUNDANCE)):
            raise ValueError("A saved virus abundance receipt requires an imported abundance_set@1")
        _, abundance = select_bundle_for_member(context, ABUNDANCE, "tpm")
    return chosen, {"products": bindings, "abundance": abundance}


def mag_report_saved_bindings(self, settings):
    """Resolve archived inputs and bind the native sample receipts when needed."""
    reader = load_hooks(self.repo / "modules/mag_virus_integration/scripts/check_saved_inputs.py")
    try:
        selected, plan = _select_saved(self, settings, reader)
        if not settings["mag_abundance"] and "mag_abundance" not in selected:
            native = bind_retained_sample_files(self, "representative_mag_abundance", "mag_abundance")
            selected["mag_abundance"] = native["files"]
            plan["native_mag_abundance"] = native
        return selected, plan, reader.bound_paths(plan)
    except ConfigError:
        raise
    except (KeyError, OSError, TypeError, ValueError) as exc:
        raise ConfigError(str(exc), code="CFG006") from exc


def mag_report_native_input(self, role):
    contracts = {
        "taxonomy": (MAG_SET, "representative_mag_taxonomy", ("taxonomy",)),
        "host_evidence": (HOST_LINKS, "representative_host_evidence", ("host_evidence",)),
        "mag_function": (
            MAG_FEATURES,
            "representative_mag_functions",
            ("mag_function", "mag_function_status"),
        ),
    }
    return bind_retained_product(self, *contracts[role])


def mag_report_viral_abundance(self):
    """Bind a catalog and coherent abundance set for the standalone report."""
    try:
        product, files = select_bundle_for_member(self, ABUNDANCE, "tpm")
        return bind_catalog(self), {"origin": product.origin, "files": files}
    except ConfigError:
        raise
    except (BindingError, OSError, KeyError, TypeError, ValueError) as exc:
        raise ConfigError(str(exc), code=getattr(exc, "code", "CFG022")) from exc


def mag_report_input(self, settings, saved, resolve, role, fallback):
    if role in saved:
        return saved[role]
    return resolve(settings, role, None if settings[role] else fallback())


def mvi_input(self, settings, key, fallback=None):
    """Explicit input first, then the enabled upstream product; otherwise a configuration error."""
    value = settings.get(key)
    if value:
        return self.data_path(value)
    if fallback:
        return fallback
    raise ValueError(f"mag_virus_integration requires {key}")
