"""Configuration hooks owned by the result_summary module."""

from control.config import SUMMARY_MATRICES, ConfigError
from control.module_hooks import load_hooks
from control.product_bindings import BindingError
from lib.abundance_bundle import check_external_policies
from lib.feature_products import declared_products, external_product, name_ok


def summary_adapters(self, sources):
    """Bind saved readers from the available input roles."""
    complete = {
        "genomad": "genomad" in sources,
        "phabox": "phabox" in sources,
        "iphop": bool({"iphop", "iphop_record"} & sources.keys()),
        "imgvr": {"imgvr", "imgvr_metadata"} <= sources.keys(),
        "dramv": "dramv" in sources,
        "abundance": set(SUMMARY_MATRICES) <= sources.keys(),
    }
    try:
        reader = load_hooks(self.repo / "modules/result_summary/scripts/retained_inputs.py")
        return reader.bound_adapters([name for name in reader.RESULT_ADAPTERS if complete[name]], sources)
    except ValueError as exc:
        raise ConfigError(str(exc), code="CFG006") from exc


def summary_abundance_markers(self, inputs, imported):
    """Choose and declare provenance files the named abundance adapter will read."""
    if not imported:
        return self.viral_abundance("status"), {}
    from lib.abundance_bundle import check_external_abundance_origins, external_abundance_markers

    matrices = {metric: inputs[metric] for metric in SUMMARY_MATRICES}
    try:
        check_external_abundance_origins(matrices)
        markers = external_abundance_markers(matrices)
    except ValueError as exc:
        raise ConfigError(str(exc), code="CFG022") from exc
    return None, {folder: self.data_path(path) for folder, path in markers.items()}


def summary_abundance(self, imports):
    """The matrices of result_summary's long abundance table: one set, never a mix (audit V48).

    All four of ``imports`` (counts, tpm, rpkm, mean_depth) when the configuration imports them; with
    none imported, all four of viral_abundance's default policy when it is enabled; otherwise none.
    Importing some of the four would put one set's values beside another's in each abundance.tsv row
    (the imported TPM next to the run's own counts, RPKM and depth): CFG022.
    """
    named = [name for name in SUMMARY_MATRICES if imports.get(name)]
    if named and len(named) < len(SUMMARY_MATRICES):
        missing = [name for name in SUMMARY_MATRICES if name not in named]
        rest = (
            f"viral_abundance's {self.viral_abundance_default()} matrices"
            if self.enabled("viral_abundance")
            else "nothing"
        )
        raise ConfigError(
            f"result_summary.imports sets {', '.join(named)} but not {', '.join(missing)}: one "
            f"abundance.tsv row would join the imported {named[0]} with {rest} for the rest. Import all "
            "four of one abundance set, or none",
            code="CFG022",
        )
    if named:
        paths = {name: self.data_path(imports[name]) for name in SUMMARY_MATRICES}
        try:
            check_external_policies(paths)
        except ValueError as exc:
            raise ConfigError(str(exc), code="CFG022") from exc
        return paths
    if self.enabled("viral_abundance"):
        return {name: self.viral_abundance(name) for name in SUMMARY_MATRICES}
    return {}


def summary_feature_inputs(self):
    return self._summary_features


def collect_summary_feature_inputs(self):
    """Select declared module products or explicit imports with the same feature contract."""
    settings = self.module("result_summary")
    names = settings["feature_products"]
    imports = settings["feature_imports"]
    for values in (names, imports):
        if not isinstance(values, list) or any(not isinstance(v, str) or not v.strip() for v in values):
            raise ConfigError("Summary feature options require lists of nonempty strings", code="CFG006")
        if len(set(values)) != len(values):
            raise ConfigError("Summary feature options cannot list a source twice", code="CFG006")
    selected, manifests = {}, []
    try:
        for item in names:
            module, _, product = item.partition(".")
            if (
                not name_ok(module)
                or not name_ok(product)
                or module == "import"
                or module not in self._contributed
            ):
                raise ValueError(f"Unknown contributed product {item!r}; use MODULE.PRODUCT")
            contract = declared_products(self._contributed[module])
            if product not in contract:
                raise ValueError(f"{item}: product is not declared in module.yaml")
            spec = contract[product]
            if self.enabled(module):
                paths = {key: self.result(module, spec[key]) for key in ("table", "status")}
            else:
                from control.reuse_source import reused_feature_paths

                paths = {
                    key: self.data_path(path)
                    for key, path in reused_feature_paths(self.reuse, module, product, spec).items()
                }
            selected[item] = {**spec, **paths}
        for entry in imports:
            manifest = self.data_path(entry)
            name, spec = external_product(manifest)
            if name in selected:
                raise ValueError(f"Duplicate imported feature source {name}")
            manifests.append(manifest)
            selected[name] = {**spec, **{key: self.data_path(spec[key]) for key in ("table", "status")}}
    except (OSError, ValueError) as exc:
        raise ConfigError(str(exc), code="CFG006") from exc
    return selected, manifests


def summary_catalog_binding(self):
    path = self.repo / "modules/result_summary/scripts/catalog_input.py"
    try:
        return load_hooks(path).bind_catalog(self)
    except BindingError as exc:
        raise ConfigError(str(exc), code=getattr(exc, "code", "CFG021")) from exc


def _config_initialize(self):
    self._summary_features = (
        self.collect_summary_feature_inputs() if self.enabled("result_summary") else ({}, [])
    )
