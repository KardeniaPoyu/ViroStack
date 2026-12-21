"""Source-preserving optional catalog annotation and abundance summaries."""

import json
import shlex
from control.module_hooks import load_hooks
from control.owner_declarations import ordered_owner_data
from control.product_bindings import select_bundle_for_member
from lib.feature_products import FEATURE_TYPE
from lib.abundance_bundle import ABUNDANCE_METRICS

_summary_reports_enabled = CTX.enabled("result_summary")
if _summary_reports_enabled or getattr(CTX, "annotation_projection_requested", lambda: False)():
    _summary_options = CTX.module("result_summary")
    _summary_imports = _summary_options["imports"]
    _summary_sources = {name: CTX.data_path(path) for name, path in _summary_imports.items() if path}
    if "members" in _summary_sources and "clusters" in _summary_sources:
        # Imported clusters and members meet the catalog's membership rules (CFG021, audit V54).
        CTX.imported_membership(_summary_sources["members"], _summary_sources["clusters"])
    _summary_statuses = {}
    # Producers declare the tables this view reads (legacy_summary_sources in their module.yaml), in
    # declaration order: a table entry is read when its module is enabled and the summary imports no
    # source of that role; a hook entry adds its module's tables itself.
    _summary_declared = ordered_owner_data(CTX.repo, "legacy_summary_sources")
    for _role, (_owner, _spec) in _summary_declared.items():
        if "hook" in _spec:
            getattr(CTX, _spec["hook"])(_summary_sources, _summary_statuses)
        elif CTX.enabled(_owner) and _spec.get("unless", _role) not in _summary_sources:
            _summary_sources[_role] = CTX.result(_owner, *_spec["table"].split("/"))
            if "status" in _spec:
                _summary_statuses[_role] = CTX.result(_owner, *_spec["status"].split("/"))
    CTX.summary_derivation_owners(_summary_sources, _summary_imports)
    # One long table, one abundance set: the four imported matrices, else the four of viral_abundance's
    # default policy; importing some of them is CFG022 (audit V48).
    _summary_sources.update(CTX.summary_abundance(_summary_imports))
    _bundle_inputs = []
    _bundle_arg = ""
    _bundle_kind = "abundance_set@1"
    _available_bundles = CTX.products(_bundle_kind)
    _has_typed_import = any(item.origin == "imported" for item in _available_bundles)
    if _has_typed_import and _summary_imports["counts"]:
        raise ConfigError(
            "Choose one typed abundance bundle or one set of imported matrices",
            code="CFG022",
        )
    if _available_bundles and not _summary_imports["counts"]:
        try:
            _bundle, _files = select_bundle_for_member(CTX, _bundle_kind, "tpm", _summary_sources.get("tpm"))
        except (KeyError, OSError, TypeError, ValueError) as exc:
            raise ConfigError(str(exc), code="CFG022") from exc
        _bundle_inputs = list(_files.values())
        _bundle_spec = {
            "manifest": _files["manifest"],
            "origin": _bundle.origin,
            "files": _files,
        }
        _bundle_arg = f" --abundance-json {shlex.quote(json.dumps(_bundle_spec, sort_keys=True))}"
        _summary_sources.update({role: _files[role] for role in ABUNDANCE_METRICS})
    _legacy_sources = {
        name: path
        for name, path in _summary_sources.items()
        if not _bundle_arg or name not in ABUNDANCE_METRICS
    }
    if ("members" in _summary_sources) != ("clusters" in _summary_sources):
        raise ValueError("result_summary requires both members and clusters or neither")
    _summary_catalog = CTX.summary_catalog_binding()
    _summary_catalog_arg = (
        f" --catalog-manifest {shlex.quote(_summary_catalog.manifest)}" if _summary_catalog.manifest else ""
    )
    _summary_metadata = CTX.config["samples"] or ""
    _summary_abundance = CTX.result("result_summary", "abundance.tsv")
    _summary_adapters = CTX.summary_adapters(_legacy_sources)
    _summary_arguments = []
    for _role, (_owner, _spec) in _summary_declared.items():
        _companion = _spec.get("companion")
        if _companion and _companion["adapter"] in _summary_adapters and _role in _summary_sources:
            _legacy_sources[_companion["role"]] = CTX.result(_owner, *_companion["table"].split("/"))
    _own_marker, _external_markers = None, {}
    if "abundance" in _summary_adapters:
        _own_marker, _external_markers = CTX.summary_abundance_markers(
            _summary_sources, bool(_summary_imports["counts"])
        )
    _abundance_marker_inputs = [_own_marker] if _own_marker else list(_external_markers.values())
    _summary_view = (
        _bundle_spec
        if _bundle_arg
        else {
            "files": {role: _legacy_sources[role] for role in ABUNDANCE_METRICS if role in _legacy_sources},
            "status": _own_marker,
            "markers": _external_markers,
        }
    )
    _default_abundance_projection = register_abundance_projection(
        _summary_abundance, _summary_catalog, _summary_view, _summary_metadata
    )
    _summary_policy = CTX.taxonomy_policy()
    if _summary_policy != "legacy":
        _summary_arguments.extend(["--taxonomy-policy", _summary_policy])
    _feature_products, _feature_manifests = (
        CTX.summary_feature_inputs() if _summary_reports_enabled else CTX.collect_summary_feature_inputs()
    )
    if _feature_products:
        _summary_arguments.extend(("--feature-products", json.dumps(_feature_products)))
    _summary_arguments = f" {shlex.join(_summary_arguments)}" if _summary_arguments else ""
    if _summary_reports_enabled:
        CTX.targets.append(CTX.result("result_summary", "status.json"))

    # Every source this run produces is read through the typed product its producer declares
    # (legacy_summary_sources: typed_product, or typed_products for a hook's roles). The retained route,
    # which reads native tables, runs only when the summary imports a source: imports keep that
    # calculation for one release (owner decision 3, 2026-12-21).
    _layout = json.loads((CTX.repo / "modules/result_summary/legacy-columns.json").read_text())
    _available_feature_names = {item.name for item in CTX.products(FEATURE_TYPE)}
    _role_products, _replaced_products = {}, {}
    for _role, (_owner, _spec) in _summary_declared.items():
        for _name, _product in _spec.get("typed_products", {}).items():
            _role_products[_name] = f"{_owner}.{_product}"
        if "typed_product" in _spec:
            _role_products[_role] = f"{_owner}.{_spec['typed_product']}"
        if "replaced_product" in _spec:
            _replaced_products[f"{_owner}.{_spec['replaced_product']}"] = _role
    _matrix_roles = set(ABUNDANCE_METRICS)
    _reference_imports = set(_layout["source_imports"])
    _imported_roles = {
        _role for _role in _summary_sources if _summary_imports.get(_role) and _role not in _reference_imports
    }
    _imported_roles |= {
        _role for _role in _summary_imports if _summary_imports[_role] and _role in _matrix_roles
    }
    _typed_route = not _imported_roles
    _typed_history = {}
    if _typed_route:
        _state_role = {alias: name for name, alias in _layout["source_path_aliases"].items()}
        _source_roles, _native_paths, _role_order, _imported_origins = {}, {}, {}, []
        _status_roles = {
            _name
            for _role, (_owner, _spec) in _summary_declared.items()
            for _name in (_spec.get("typed_products") or ({_role: None} if "status" in _spec else {}))
        }
        for _role, _path in _summary_sources.items():
            if _role in _matrix_roles or _role in _reference_imports:
                continue
            _product = _role_products.get(_role)
            if _product is None or _product not in _available_feature_names:
                raise ConfigError(
                    f"result_summary reads {_role} from this run but its producer publishes no typed product",
                    code="CFG024",
                )
            _name = _state_role.get(_role, _role)
            _role_order[_product] = _name
            if _name in _layout["source_states"].values():
                if _product in _source_roles and _source_roles[_product] != _name:
                    raise ValueError(f"{_product} stands in for more than one summary source")
                _source_roles[_product] = _name
                _native_paths[_name] = _path
                # A table the producer did not write itself (its status was not bound, e.g. DRAM-v
                # annotations supplied to another module) keeps the origin `imported`, as before.
                if _role not in _summary_statuses and _role in _status_roles:
                    _imported_origins.append(_name)
        _typed_history = {
            "source_roles": _source_roles,
            "native_source_paths": _native_paths,
            "role_products": _role_order,
        }
        if _imported_origins:
            _typed_history["imported_origins"] = _imported_origins
        _references = {
            name: _summary_sources[name] for name in _reference_imports if name in _summary_sources
        }
        if _references:
            _typed_history["imported_source_paths"] = _references
        _legacy_sources = {}
    # Every available product of this type is handled by the same rule. Explicit older
    # feature imports are still accepted through the existing settings.
    _all_feature_products = dict(_feature_products)
    for _binding in CTX.products(FEATURE_TYPE):
        # An explicit retained host table replaces the automatic projection of that same source.
        if (
            _binding.name in _replaced_products
            and _summary_imports[_replaced_products[_binding.name]]
            and _binding.name not in _feature_products
        ):
            continue
        _spec = dict(type=FEATURE_TYPE, **_binding.files, fields=_binding.fields)
        if _binding.name in _all_feature_products and _spec != _all_feature_products[_binding.name]:
            raise ConfigError(f"Conflicting sources for {_binding.name}", code="CFG006")
        CTX.product(FEATURE_TYPE, name=_binding.name)
        _all_feature_products[_binding.name] = _spec
    if _typed_route and "imgvr_metadata" in _summary_sources and "imgvr" in _summary_sources:
        # The imported IMG/VR metadata table is read for the designated targets of this run's IMG/VR
        # feature product, the cells the earlier summary wrote (imgvr_lineage, imgvr_host, ...).
        _imgvr_product = _all_feature_products[_role_products["imgvr"]]
        _imgvr_metadata_spec = {
            "type": FEATURE_TYPE,
            "table": CTX.work("result_summary", "imgvr_metadata", "features.tsv"),
            "status": CTX.work("result_summary", "imgvr_metadata", "features.status.json"),
            "fields": load_hooks(
                CTX.repo / "modules/result_summary/scripts/imgvr_metadata_product.py"
            ).FIELDS,
        }

        _all_feature_products["result_summary.imgvr_metadata"] = _imgvr_metadata_spec
        _typed_history["role_products"]["result_summary.imgvr_metadata"] = "imgvr_metadata"

        rule project_summary_imgvr_metadata:
            input:
                catalog=_summary_catalog.sequence_file,
                imgvr_table=_imgvr_product["table"],
                imgvr_status=_imgvr_product["status"],
                metadata=_summary_sources["imgvr_metadata"],
            output:
                table=_imgvr_metadata_spec["table"],
                status=_imgvr_metadata_spec["status"],
            log:
                CTX.log("result_summary", "shared", "imgvr_metadata.log"),
            benchmark:
                CTX.log("result_summary", "shared", "imgvr_metadata.benchmark.tsv")
            conda:
                CTX.env("core-python")
            params:
                script=str(CTX.repo / "modules/result_summary/scripts/imgvr_metadata_product.py"),
            shell:
                "python {params.script:q} --catalog {input.catalog:q} --imgvr-table {input.imgvr_table:q} "
                "--imgvr-status {input.imgvr_status:q} --metadata {input.metadata:q} "
                "--table {output.table:q} --status {output.status:q} > {log:q} 2>&1"

    if _typed_route:
        # Products are read in the order of the earlier view's observation groups (that order decides
        # the sparse header); a derived group is read from the product its owner declares.
        for _name, (_owner, _spec) in ordered_owner_data(CTX.repo, "legacy_summary_derivations").items():
            if "typed_product" in _spec:
                _typed_history["role_products"].setdefault(f"{_owner}.{_spec['typed_product']}", _name)
        _groups = [
            *_layout["observations_before_derivations"],
            *_layout["derived_observations"],
            *_layout["observations_after_derivations"],
        ]
        _group_of = {"members": "membership", "clusters": "membership"}
        _position = {
            _product: _groups.index(_group_of.get(_role, _role))
            for _product, _role in _typed_history.pop("role_products").items()
            if _group_of.get(_role, _role) in _groups
        }
        # The stand-ins of the view's sources fill its columns first, in the order of the view's
        # groups; any other product follows in its declared order and fills the columns its fields
        # name (compatibility_name), as the typed route did before. An explicitly selected product
        # keeps its own columns (module__product__field).
        _typed_history["emitter_order"] = [
            *sorted(
                (_product for _product in _all_feature_products if _product in _position),
                key=_position.get,
            ),
            *(
                _product
                for _product in _all_feature_products
                if _product not in _position and _product not in _feature_products
            ),
        ]
        if _feature_products:
            _typed_history["explicit_products"] = list(_feature_products)
        if _summary_policy != "legacy":
            _typed_history["status"] = {"taxonomy_policy": _summary_policy}
    _feature_paths = sorted(
        {
            *_feature_manifests,
            *(spec[key] for spec in _all_feature_products.values() for key in ("table", "status")),
        }
    )
    if _summary_reports_enabled:
        CTX.targets.append(CTX.result("result_summary", "feature_status.json"))
    _summary_handoff = CTX.work("result_summary", "report_handoff.json")
    _summary_view_args = (
        f"--report-handoff {shlex.quote(_summary_handoff)}"
        if _summary_reports_enabled
        else "--annotation-only"
    )
    _summary_annotation = CTX.result("result_summary", "annotation.tsv")
    _default_annotation_projection = {
        "table": _summary_annotation,
        "contamination_flags": "contamination_flags" in _summary_sources,
    }
    _needs_legacy = not _typed_route
    if _needs_legacy:
        _retained_input_module = load_hooks(
            CTX.repo / "modules/result_summary/scripts/retained_inputs.py"
        )
        try:
            _summary_binding = _retained_input_module.encode_retained_inputs(
                _legacy_sources,
                _summary_adapters,
                _summary_statuses,
                abundance_status=_own_marker,
                abundance_markers=_external_markers,
            )
        except ValueError as exc:
            raise ConfigError(str(exc), code="CFG006") from exc

        rule build_result_summary:
            input:
                catalog=_summary_catalog.sequence_file,
                catalog_manifest=([_summary_catalog.manifest] if _summary_catalog.manifest else []),
                sources=[*_legacy_sources.values(), *_bundle_inputs],
                statuses=[*_summary_statuses.values(), *_abundance_marker_inputs],
                features=_feature_paths,
                metadata=[_summary_metadata] if _summary_metadata else [],
                abundance_projection=_default_abundance_projection,
            output:
                features=CTX.result("result_summary", "features.tsv"),
                columns=CTX.result("result_summary", "features.columns.tsv"),
                feature_sources=CTX.result("result_summary", "feature_sources.tsv"),
                feature_status=CTX.result("result_summary", "feature_status.json"),
                retained_inputs=directory(CTX.result("result_summary", "retained_inputs")),
                annotation=_summary_annotation,
                states=CTX.result("result_summary", "sources.tsv"),
                handoff=_summary_handoff if _summary_reports_enabled else [],
            log:
                CTX.log("result_summary", "shared", "summary.log"),
            benchmark:
                CTX.log("result_summary", "shared", "summary.benchmark.tsv")
            conda:
                CTX.env("core-python")
            params:
                script=str(CTX.repo / "modules/result_summary/scripts/publish_summary.py"),
                binding=_summary_binding,
                products=json.dumps(_all_feature_products, sort_keys=True),
                retained_args=f"{_summary_arguments}{_bundle_arg} --published-abundance",
                metadata_arg=(f" --metadata {shlex.quote(_summary_metadata)}" if _summary_metadata else ""),
                out=CTX.result("result_summary"),
                catalog_receipt=_summary_catalog_arg,
                view_args=_summary_view_args,
                identity=CTX.taxonomy_thresholds()[0],
                coverage=CTX.taxonomy_thresholds()[1],
            shell:
                "python {params.script:q} --catalog {input.catalog:q}{params.catalog_receipt} --retained-inputs {params.binding:q}"
                " --merge-products-json {params.products:q}{params.metadata_arg} --out {params.out:q} "
                "--imgvr-identity {params.identity} --imgvr-coverage {params.coverage}{params.retained_args} {params.view_args} > {log:q} 2>&1"

    if not _needs_legacy:
        _typed_summary_history = {
            _key: _value for _key, _value in _typed_history.items() if _value or _key == "emitter_order"
        }

        rule publish_typed_summary:
            input:
                catalog=_summary_catalog.sequence_file,
                catalog_manifest=([_summary_catalog.manifest] if _summary_catalog.manifest else []),
                features=_feature_paths,
                abundance_members=_bundle_inputs,
                metadata=[_summary_metadata] if _summary_metadata else [],
                abundance_projection=_default_abundance_projection,
            output:
                features=CTX.result("result_summary", "features.tsv"),
                columns=CTX.result("result_summary", "features.columns.tsv"),
                feature_sources=CTX.result("result_summary", "feature_sources.tsv"),
                feature_status=CTX.result("result_summary", "feature_status.json"),
                annotation=_summary_annotation,
                sources=CTX.result("result_summary", "sources.tsv"),
                handoff=_summary_handoff if _summary_reports_enabled else [],
            log:
                CTX.log("result_summary", "shared", "summary.log"),
            benchmark:
                CTX.log("result_summary", "shared", "summary.benchmark.tsv")
            conda:
                CTX.env("core-python")
            params:
                script=str(CTX.repo / "modules/result_summary/scripts/publish_summary.py"),
                products=json.dumps(_all_feature_products, sort_keys=True),
                history=json.dumps(_typed_summary_history),
                bundle=f"{_bundle_arg} --published-abundance",
                metadata=(f" --metadata {shlex.quote(_summary_metadata)}" if _summary_metadata else ""),
                out=CTX.result("result_summary"),
                catalog_receipt=_summary_catalog_arg,
                view_args=_summary_view_args,
                results=str(CTX.run / "results"),
            shell:
                "python {params.script:q} --catalog {input.catalog:q}{params.catalog_receipt} --products-json {params.products:q}"
                " --history-json {params.history:q} --outdir {params.out:q} --results {params.results:q}"
                "{params.bundle}{params.metadata} {params.view_args} > {log:q} 2>&1"
