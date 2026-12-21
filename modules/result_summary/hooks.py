"""Configuration hooks owned by the result_summary module."""

from control.config import SUMMARY_MATRICES, ConfigError
from control.owner_declarations import ordered_owner_data
from control.module_hooks import load_hooks
from control.product_bindings import BindingError
from lib.abundance_bundle import ABUNDANCE_METRICS, check_external_policies
from lib.contracts import read_json
from lib.feature_products import declared_products, external_product, name_ok


def summary_adapters(self, sources):
    """Bind saved readers from the available input roles."""
    reader = load_hooks(self.repo / "modules/result_summary/scripts/retained_inputs.py")
    if unread := reader.unread_sources(sources):
        raise ConfigError(reader.unread_source_message(unread, code=False), code="CFG024")
    try:
        return reader.available_adapters(sources)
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


def summary_report_copies(self, sources, imports):
    """Old report files that are byte copies of another module's products, by report branch.

    A branch is selected as the old writer selected it: an abundance set and one of its sources. Its
    files then come from the module that declares the branch under compatibility_reports; that
    module must be enabled (CFG025; owner decision 2026-12-21). The second value lists the selected
    branches with an imported input, which those modules cannot read: they keep the old calculation
    until the owner decides how imports reach the modules (goal-refactor-merge.md, question 3).
    """
    layout = read_json(self.repo / "modules/result_summary/legacy-columns.json")
    owners = ordered_owner_data(self.repo, "compatibility_reports")
    aliases = layout["source_path_aliases"]

    def present(role):
        return role in sources or aliases.get(role) in sources

    copies, recomputed = {}, []
    if not all(metric in sources for metric in ABUNDANCE_METRICS):
        return copies, recomputed
    for branch, roles in layout["report_requirements"].items():
        if not any(present(role) for role in roles):
            continue
        imported = [role for role in roles if present(role) and imports.get(role)]
        imported += [
            role
            for role, needs in layout["report_import_inputs"][branch].items()
            if present(needs) and imports.get(role)
        ]
        imported += [metric for metric in ABUNDANCE_METRICS if imports.get(metric)]
        if imported:
            recomputed.append(branch)
            continue
        files = layout["report_files"][branch]
        if branch not in owners:
            raise ConfigError(
                f"result_summary's {branch} report ({', '.join(files)}) has no installed module that "
                "produces it",
                code="CFG025",
            )
        owner, spec = owners[branch]
        if sorted(spec["files"]) != sorted(files):
            raise ValueError(f"{owner}: compatibility_reports.{branch} must name {', '.join(files)}")
        if not self.enabled(owner):
            raise ConfigError(
                f"result_summary's {branch} report ({', '.join(files)}) is now a copy of the {owner} "
                f"products; enable modules.{owner}",
                code="CFG025",
            )
        copies[branch] = {name: self.result(owner, *path.split("/")) for name, path in spec["files"].items()}
    return copies, recomputed


def summary_derivation_owners(self, sources, imports):
    """Stop when a derived summary column group has sources of this run but its module is off.

    A module that owns columns the summary derives (taxonomy_consensus: consensus_*) declares the
    source roles under legacy_summary_derivations.NAME.sources. When one of them is a source of this
    run, that module must be enabled (CFG026; owner decision 2026-12-21): the columns are never left
    empty without a word. Sources that are all imported keep the old calculation for one release
    (goal-refactor-merge.md, decision 3).
    """
    for name, (owner, spec) in ordered_owner_data(self.repo, "legacy_summary_derivations").items():
        roles = spec.get("sources", [])
        if not isinstance(roles, list) or any(not isinstance(role, str) for role in roles):
            raise ValueError(f"{owner}: legacy_summary_derivations.{name}.sources must list source roles")
        this_run = [role for role in roles if role in sources and not imports.get(role)]
        if this_run and not self.enabled(owner):
            raise ConfigError(
                f"result_summary has {', '.join(this_run)} from this run, and its {name} columns come from "
                f"{owner}; enable modules.{owner}",
                code="CFG026",
            )


def summary_catalog_binding(self):
    from lib.catalog_input import bind_catalog

    try:
        return bind_catalog(self)
    except BindingError as exc:
        raise ConfigError(str(exc), code=getattr(exc, "code", "CFG021")) from exc


def _config_initialize(self):
    self._summary_features = (
        self.collect_summary_feature_inputs() if self.enabled("result_summary") else ({}, [])
    )
