"""Source-preserving optional catalog annotation and abundance summaries."""

import json
import shlex
from control.module_hooks import load_hooks
from control.product_bindings import select_bundle_for_member
from lib.feature_products import FEATURE_TYPE
from lib.abundance_bundle import ABUNDANCE_METRICS

if CTX.enabled("result_summary"):
    _summary_options = CTX.module("result_summary")
    _summary_imports = _summary_options["imports"]
    _summary_sources = {name: CTX.data_path(path) for name, path in _summary_imports.items() if path}
    if "members" in _summary_sources and "clusters" in _summary_sources:
        # Imported clusters and members meet the catalog's membership rules (CFG021, audit V54).
        CTX.imported_membership(_summary_sources["members"], _summary_sources["clusters"])
    _summary_statuses = {}
    if CTX.enabled("viral_annotation"):
        for _tool, _selected in CTX.module("viral_annotation")["tools"].items():
            if _selected and _tool not in _summary_sources:
                _summary_sources[_tool] = CTX.result(
                    "viral_annotation",
                    _tool,
                    "taxonomy.tsv" if _tool == "genomad" else "native.tsv",
                )
                _summary_statuses[_tool] = CTX.result("viral_annotation", _tool, "status.json")
    if "dramv" in _summary_sources:
        _summary_sources["dramv"] = CTX.dramv_annotations()
        # The state comes from the table read: the producer's status only with its own table; an
        # imported DRAM-v table (another module's import wins over the producer) has none (audit V49).
        if _summary_sources["dramv"] != CTX.result("viral_annotation", "dramv", "annotations.tsv"):
            _summary_statuses.pop("dramv", None)
    if CTX.enabled("host_prediction") and "iphop" not in _summary_sources:
        _summary_sources["iphop_record"] = CTX.result("host_prediction", "prediction", "predictions.json")
    # CrisprOpenDB is parallel host evidence: imports.crispropendb, else the same run's module.
    # An import has no status.json: its state is `completed`, origin `imported` (as every import).
    if CTX.enabled("crispr_host_prediction") and "crispropendb" not in _summary_sources:
        _summary_sources["crispropendb"] = CTX.result("crispr_host_prediction", "host_evidence.tsv")
        _summary_statuses["crispropendb"] = CTX.result("crispr_host_prediction", "status.json")
    # Likely-bacterial / plasmid-like flags are appended as columns; nothing is filtered.
    if CTX.enabled("contamination_flags") and "contamination_flags" not in _summary_sources:
        _summary_sources["contamination_flags"] = CTX.result("contamination_flags", "votu_flags.tsv")
        _summary_statuses["contamination_flags"] = CTX.result("contamination_flags", "status.json")
    if CTX.enabled("catalog_quality") and "checkv" not in _summary_sources:
        _summary_sources["checkv"] = CTX.result("catalog_quality", "quality_summary.tsv")
        _summary_statuses["checkv"] = CTX.result("catalog_quality", "status.json")
    if CTX.enabled("viral_catalog"):
        for _name, _file in (("members", "members.tsv"), ("clusters", "clusters.tsv")):
            if _name not in _summary_sources:
                _summary_sources[_name] = CTX.result("viral_catalog", _file)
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
    _summary_projection_inputs = []
    _summary_projection_arg = ""
    if _bundle_arg:
        _default_abundance_projection = register_abundance_projection(
            _summary_abundance, _summary_catalog, _bundle_spec, _summary_metadata
        )
        _summary_projection_inputs = [_default_abundance_projection]
        _summary_projection_arg = " --published-abundance"
    _summary_adapters = CTX.summary_adapters(_legacy_sources)
    _summary_arguments = []
    if "iphop" in _summary_adapters and "iphop_record" in _summary_sources:
        _legacy_sources["iphop_native"] = CTX.result("host_prediction", "prediction", "native")
    _own_marker, _external_markers = None, {}
    if "abundance" in _summary_adapters:
        _own_marker, _external_markers = CTX.summary_abundance_markers(
            _summary_sources, bool(_summary_imports["counts"])
        )
    _abundance_marker_inputs = [_own_marker] if _own_marker else list(_external_markers.values())
    _summary_policy = CTX.taxonomy_policy()
    if _summary_policy != "legacy":
        _summary_arguments.extend(["--taxonomy-policy", _summary_policy])
    _feature_products, _feature_manifests = CTX.summary_feature_inputs()
    if _feature_products:
        _summary_arguments.extend(("--feature-products", json.dumps(_feature_products)))
    _summary_arguments = f" {shlex.join(_summary_arguments)}" if _summary_arguments else ""
    CTX.targets.append(CTX.result("result_summary", "status.json"))

    _typed_history = {}
    _available_feature_names = {item.name for item in CTX.products(FEATURE_TYPE)}
    _compatibility_paths = set()
    if (
        {"members", "clusters"} <= _legacy_sources.keys()
        and not (_summary_imports["members"] or _summary_imports["clusters"])
        and "viral_catalog.membership" in _available_feature_names
    ):
        _compatibility_paths.update(("members", "clusters"))
    if (
        "checkv" in _legacy_sources
        and not _summary_imports["checkv"]
        and "catalog_quality.quality" in _available_feature_names
    ):
        _compatibility_paths.add("checkv")
    if (
        _legacy_sources.keys() <= _compatibility_paths
        and not _feature_products
        and _summary_policy == "legacy"
    ):
        if "checkv" in _compatibility_paths:
            _typed_history = {
                "source_roles": {"catalog_quality.quality": "checkv"},
                "native_source_paths": {"checkv": _legacy_sources["checkv"]},
            }
        for _source in _compatibility_paths:
            _legacy_sources.pop(_source)
    # Every available product of this type is handled by the same rule. Explicit older
    # feature imports are still accepted through the existing settings.
    _all_feature_products = dict(_feature_products)
    for _binding in CTX.products(FEATURE_TYPE):
        # An explicit retained host table replaces the automatic projection of that same source.
        if (
            _binding.name == "crispr_host_prediction.features"
            and _summary_imports["crispropendb"]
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
    CTX.targets.append(CTX.result("result_summary", "feature_status.json"))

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
                abundance_projection=_summary_projection_inputs,
            output:
                features=CTX.result("result_summary", "features.tsv"),
                columns=CTX.result("result_summary", "features.columns.tsv"),
                feature_sources=CTX.result("result_summary", "feature_sources.tsv"),
                feature_status=CTX.result("result_summary", "feature_status.json"),
                retained_inputs=directory(CTX.result("result_summary", "retained_inputs")),
                annotation=CTX.result("result_summary", "annotation.tsv"),
                abundance=[] if _summary_projection_inputs else _summary_abundance,
                states=CTX.result("result_summary", "sources.tsv"),
                status=CTX.result("result_summary", "status.json"),
                lifestyle=CTX.result("result_summary", "lifestyle_by_sample.tsv"),
                lifestyle_summary=CTX.result("result_summary", "lifestyle_summary.tsv"),
                host=CTX.result("result_summary", "host_coupling.tsv"),
                host_summary=CTX.result("result_summary", "host_coupling_aggregates.tsv"),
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
                retained_args=f"{_summary_arguments}{_bundle_arg}{_summary_projection_arg}",
                metadata_arg=(f" --metadata {shlex.quote(_summary_metadata)}" if _summary_metadata else ""),
                out=CTX.result("result_summary"),
                catalog_receipt=_summary_catalog_arg,
                identity=_summary_options["extensions"]["imgvr_identity_percent"],
                coverage=_summary_options["extensions"]["imgvr_query_coverage_percent"],
            shell:
                "python {params.script:q} --catalog {input.catalog:q}{params.catalog_receipt} --retained-inputs {params.binding:q}"
                " --merge-products-json {params.products:q}{params.metadata_arg} --out {params.out:q} "
                "--imgvr-identity {params.identity} --imgvr-coverage {params.coverage}{params.retained_args} > {log:q} 2>&1"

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
                abundance_projection=_summary_projection_inputs,
            output:
                features=CTX.result("result_summary", "features.tsv"),
                columns=CTX.result("result_summary", "features.columns.tsv"),
                feature_sources=CTX.result("result_summary", "feature_sources.tsv"),
                feature_status=CTX.result("result_summary", "feature_status.json"),
                annotation=CTX.result("result_summary", "annotation.tsv"),
                abundance=[] if _summary_projection_inputs else _summary_abundance,
                sources=CTX.result("result_summary", "sources.tsv"),
                status=CTX.result("result_summary", "status.json"),
                lifestyle=CTX.result("result_summary", "lifestyle_by_sample.tsv"),
                lifestyle_summary=CTX.result("result_summary", "lifestyle_summary.tsv"),
                host=CTX.result("result_summary", "host_coupling.tsv"),
                host_summary=CTX.result("result_summary", "host_coupling_aggregates.tsv"),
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
                bundle=f"{_bundle_arg}{_summary_projection_arg}",
                metadata=(f" --metadata {shlex.quote(_summary_metadata)}" if _summary_metadata else ""),
                out=CTX.result("result_summary"),
                catalog_receipt=_summary_catalog_arg,
                results=str(CTX.run / "results"),
            shell:
                "python {params.script:q} --catalog {input.catalog:q}{params.catalog_receipt} --products-json {params.products:q}"
                " --history-json {params.history:q} --outdir {params.out:q} --results {params.results:q}"
                "{params.bundle}{params.metadata} > {log:q} 2>&1"

    _virome_ext = _summary_options["extensions"]
    _summary_annotation = CTX.result("result_summary", "annotation.tsv")
    _summary_state = CTX.result("result_summary", "status.json")
    _summary_source_table = CTX.result("result_summary", "sources.tsv")
    _ext_out = CTX.result("result_summary", "extensions")
    _has_taxonomy = any(k in _summary_sources for k in ("genomad", "phabox")) or all(
        k in _summary_sources for k in ("imgvr", "imgvr_metadata")
    )
    _has_host = any(
        k in _summary_sources for k in ("iphop", "iphop_record", "phabox", "crispropendb")
    ) or all(k in _summary_sources for k in ("imgvr", "imgvr_metadata"))
    _has_abundance = all(k in _summary_sources for k in ("counts", "tpm", "rpkm", "mean_depth"))
    if (
        any(
            _virome_ext[k]
            for k in (
                "taxonomy_composition",
                "imgvr_comparison",
                "amg_context",
                "amg_summary",
            )
        )
        and not _has_abundance
    ):
        raise ValueError("Selected result_summary extensions require abundance matrices")
    if _virome_ext["taxonomy_composition"] and not _has_taxonomy:
        raise ValueError("Taxonomy composition requires geNomAD, PhaBOX, or IMG/VR metadata")
    if _virome_ext["imgvr_comparison"] and "imgvr" not in _summary_sources:
        raise ValueError("IMG/VR comparison requires an enabled or imported IMG/VR search")
    if _virome_ext["lifestyle_evidence"] and "phabox" not in _summary_sources:
        raise ValueError("Lifestyle evidence requires PhaBOX")
    if any(_virome_ext[k] for k in ("host_evidence", "amg_host")) and not _has_host:
        raise ValueError("Host evidence requires an observed host prediction source")
    if (
        not 0 < _virome_ext["imgvr_identity_percent"] <= 100
        or not 0 < _virome_ext["imgvr_query_coverage_percent"] <= 100
    ):
        raise ValueError("IMG/VR thresholds (taxonomy rule and comparison) must be in (0,100]")
    if _virome_ext["amg_neighbor_window"] < 1:
        raise ValueError("AMG neighbor window must be positive")
    _ext_amg = None
    if any(_virome_ext[k] for k in ("amg_context", "amg_summary", "amg_host")):
        if _virome_ext["amg_genes"]:
            _ext_amg = CTX.data_path(_virome_ext["amg_genes"])
        elif CTX.enabled("amg_evidence"):
            _ext_amg = CTX.result("amg_evidence", "genes.tsv")
            # The AMG tables take detection from the matrix amg_evidence reads; a summary bound to
            # another matrix stops (CFG020, audit V30). An imported gene table is checked at run time.
            CTX.amg_summary_abundance(_summary_sources.get("tpm"))
        else:
            raise ValueError(
                "Selected AMG extension requires amg_evidence or an explicit AMG genes table"
            )
    _ext_dramv = None
    if _virome_ext["amg_context"]:
        _ext_dramv = CTX.dramv_annotations()
    if _virome_ext["taxonomy_composition"]:

        rule summary_taxonomy_composition:
            input:
                annotation=_summary_annotation,
                abundance=_summary_abundance,
                status=_summary_state,
                sources=_summary_source_table,
            output:
                table=CTX.result(
                    "result_summary",
                    "extensions",
                    "taxonomy_composition_by_sample.tsv",
                ),
                status=CTX.result("result_summary", "extensions", "taxonomy_status.json"),
            log:
                CTX.log("result_summary", "shared", "taxonomy_composition.log"),
            benchmark:
                CTX.log("result_summary", "shared", "taxonomy_composition.benchmark.tsv")
            conda:
                CTX.env("core-python")
            params:
                script=str(CTX.repo / "modules/taxonomy_composition/scripts/run.py"),
                out=_ext_out,
            shell:
                "python {params.script:q} --annotation {input.annotation:q} --abundance {input.abundance:q} --summary-status {input.status:q} --sources {input.sources:q} --output {params.out:q} > {log:q} 2>&1"

    CTX.targets.extend(
        selected_outputs({"summary_taxonomy_composition": _virome_ext["taxonomy_composition"]})
    )
    if _virome_ext["imgvr_comparison"]:

        rule summary_imgvr_comparison:
            input:
                annotation=_summary_annotation,
                abundance=_summary_abundance,
                status=_summary_state,
                sources=_summary_source_table,
            output:
                votu=CTX.result("result_summary", "extensions", "novelty_by_votu.tsv"),
                sample=CTX.result("result_summary", "extensions", "novelty_by_sample.tsv"),
                manifest=CTX.result("result_summary", "extensions", "novelty_threshold_manifest.tsv"),
                status=CTX.result("result_summary", "extensions", "imgvr_status.json"),
            log:
                CTX.log("result_summary", "shared", "imgvr_comparison.log"),
            benchmark:
                CTX.log("result_summary", "shared", "imgvr_comparison.benchmark.tsv")
            conda:
                CTX.env("core-python")
            params:
                script=str(CTX.repo / "modules/reference_novelty/scripts/run.py"),
                out=_ext_out,
                identity=_virome_ext["imgvr_identity_percent"],
                coverage=_virome_ext["imgvr_query_coverage_percent"],
            shell:
                "python {params.script:q} --annotation {input.annotation:q} --abundance {input.abundance:q} --summary-status {input.status:q} --sources {input.sources:q} --output {params.out:q} --identity {params.identity} --coverage {params.coverage} > {log:q} 2>&1"

    CTX.targets.extend(selected_outputs({"summary_imgvr_comparison": _virome_ext["imgvr_comparison"]}))
    if _virome_ext["lifestyle_evidence"]:

        rule summary_lifestyle_evidence:
            input:
                annotation=_summary_annotation,
                abundance=_summary_abundance,
                status=_summary_state,
                sources=_summary_source_table,
            output:
                evidence=CTX.result("result_summary", "extensions", "lifestyle_tool_evidence.tsv"),
                consensus=CTX.result("result_summary", "extensions", "lifestyle_consensus.tsv"),
                status=CTX.result("result_summary", "extensions", "lifestyle_status.json"),
            log:
                CTX.log("result_summary", "shared", "lifestyle_evidence.log"),
            benchmark:
                CTX.log("result_summary", "shared", "lifestyle_evidence.benchmark.tsv")
            conda:
                CTX.env("core-python")
            params:
                script=str(CTX.repo / "modules/lifestyle_summary/scripts/evidence.py"),
                out=_ext_out,
            shell:
                "python {params.script:q} --annotation {input.annotation:q} --abundance {input.abundance:q} --summary-status {input.status:q} --sources {input.sources:q} --output {params.out:q} > {log:q} 2>&1"

    CTX.targets.extend(
        selected_outputs({"summary_lifestyle_evidence": _virome_ext["lifestyle_evidence"]})
    )
    if _virome_ext["host_evidence"]:

        rule summary_host_evidence:
            input:
                annotation=_summary_annotation,
                abundance=_summary_abundance,
                status=_summary_state,
                sources=_summary_source_table,
            output:
                evidence=CTX.result("result_summary", "extensions", "host_evidence.tsv"),
                consensus=CTX.result("result_summary", "extensions", "host_consensus.tsv"),
                sankey=CTX.result("result_summary", "extensions", "host_sankey.tsv"),
                status=CTX.result("result_summary", "extensions", "host_status.json"),
            log:
                CTX.log("result_summary", "shared", "host_evidence.log"),
            benchmark:
                CTX.log("result_summary", "shared", "host_evidence.benchmark.tsv")
            conda:
                CTX.env("core-python")
            params:
                script=str(CTX.repo / "modules/host_summary/scripts/evidence.py"),
                out=_ext_out,
            shell:
                "python {params.script:q} --annotation {input.annotation:q} --abundance {input.abundance:q} --summary-status {input.status:q} --sources {input.sources:q} --output {params.out:q} > {log:q} 2>&1"

    CTX.targets.extend(selected_outputs({"summary_host_evidence": _virome_ext["host_evidence"]}))
    if _virome_ext["amg_context"]:

        rule summary_amg_context:
            input:
                annotation=_summary_annotation,
                abundance=_summary_abundance,
                status=_summary_state,
                sources=_summary_source_table,
                amg=_ext_amg,
                dramv=_ext_dramv,
            output:
                context=CTX.result("result_summary", "extensions", "amg_context.tsv"),
                carrier=CTX.result("result_summary", "extensions", "amg_carrier_abundance.tsv"),
                status=CTX.result("result_summary", "extensions", "amg-context_status.json"),
            log:
                CTX.log("result_summary", "shared", "amg_context.log"),
            benchmark:
                CTX.log("result_summary", "shared", "amg_context.benchmark.tsv")
            conda:
                CTX.env("core-python")
            params:
                script=str(CTX.repo / "modules/amg_summary/scripts/context.py"),
                out=_ext_out,
                window=_virome_ext["amg_neighbor_window"],
            shell:
                "python {params.script:q} --annotation {input.annotation:q} --abundance {input.abundance:q} --summary-status {input.status:q} --sources {input.sources:q} --amg {input.amg:q} --dramv {input.dramv:q} --output {params.out:q} --window {params.window} > {log:q} 2>&1"

    CTX.targets.extend(selected_outputs({"summary_amg_context": _virome_ext["amg_context"]}))
    if _virome_ext["amg_summary"]:

        rule summary_amg_tiers:
            input:
                annotation=_summary_annotation,
                abundance=_summary_abundance,
                status=_summary_state,
                sources=_summary_source_table,
                amg=_ext_amg,
            output:
                tiers=CTX.result("result_summary", "extensions", "amg_tier_summary.tsv"),
                ko=CTX.result("result_summary", "extensions", "amg_ko_summary.tsv"),
                status=CTX.result("result_summary", "extensions", "amg-summary_status.json"),
            log:
                CTX.log("result_summary", "shared", "amg_summary.log"),
            benchmark:
                CTX.log("result_summary", "shared", "amg_summary.benchmark.tsv")
            conda:
                CTX.env("core-python")
            params:
                script=str(CTX.repo / "modules/amg_summary/scripts/tiers.py"),
                out=_ext_out,
            shell:
                "python {params.script:q} --annotation {input.annotation:q} --abundance {input.abundance:q} --summary-status {input.status:q} --sources {input.sources:q} --amg {input.amg:q} --output {params.out:q} > {log:q} 2>&1"

    CTX.targets.extend(selected_outputs({"summary_amg_tiers": _virome_ext["amg_summary"]}))
    if _virome_ext["amg_host"]:

        rule summary_amg_host:
            input:
                annotation=_summary_annotation,
                abundance=_summary_abundance,
                status=_summary_state,
                sources=_summary_source_table,
                amg=_ext_amg,
            output:
                table=CTX.result("result_summary", "extensions", "amg_host_summary.tsv"),
                status=CTX.result("result_summary", "extensions", "amg-host_status.json"),
            log:
                CTX.log("result_summary", "shared", "amg_host.log"),
            benchmark:
                CTX.log("result_summary", "shared", "amg_host.benchmark.tsv")
            conda:
                CTX.env("core-python")
            params:
                script=str(CTX.repo / "modules/amg_summary/scripts/hosts.py"),
                out=_ext_out,
            shell:
                "python {params.script:q} --annotation {input.annotation:q} --abundance {input.abundance:q} --summary-status {input.status:q} --sources {input.sources:q} --amg {input.amg:q} --output {params.out:q} > {log:q} 2>&1"

    CTX.targets.extend(selected_outputs({"summary_amg_host": _virome_ext["amg_host"]}))
