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

    _typed_history = {}
    _available_feature_names = {item.name for item in CTX.products(FEATURE_TYPE)}
    _compatibility_paths = set()
    # A role whose producer also publishes a typed product is read from that product when the
    # retained route is otherwise unneeded (every role of the product present, none imported).
    _typed_roles, _replaced_products = {}, {}
    for _role, (_owner, _spec) in _summary_declared.items():
        if "typed_product" in _spec:
            _typed_roles.setdefault(f"{_owner}.{_spec['typed_product']}", []).append((_role, _spec))
        if "replaced_product" in _spec:
            _replaced_products[f"{_owner}.{_spec['replaced_product']}"] = _role
    for _product, _entries in _typed_roles.items():
        _roles = [_role for _role, _ in _entries]
        if (
            set(_roles) <= _legacy_sources.keys()
            and not any(_summary_imports[_role] for _role in _roles)
            and _product in _available_feature_names
        ):
            _compatibility_paths.update(_roles)
    if (
        _legacy_sources.keys() <= _compatibility_paths
        and not _feature_products
        and _summary_policy == "legacy"
    ):
        for _product, _entries in _typed_roles.items():
            for _role, _spec in _entries:
                if _spec.get("typed_history") and _role in _compatibility_paths:
                    _typed_history = {
                        "source_roles": {_product: _role},
                        "native_source_paths": {_role: _legacy_sources[_role]},
                    }
        for _source in _compatibility_paths:
            _legacy_sources.pop(_source)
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

    _needs_legacy = bool(_legacy_sources or _feature_products or _summary_policy != "legacy")
    if _needs_legacy:
        _retained_input_module = load_hooks(CTX.repo / "modules/result_summary/scripts/retained_inputs.py")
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
            "emitter_order": list(_all_feature_products),
            **_typed_history,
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
