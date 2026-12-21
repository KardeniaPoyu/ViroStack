"""Descriptive aggregation of saved host evidence and an abundance set."""

import json
import shlex
from control.product_bindings import bundle_member_paths as _host_member_paths
from control.product_bindings import BindingError, select_product
from lib.catalog_input import bind_catalog as _host_bind_catalog
from lib.contracts import schema_registry as _host_schema_registry

if CTX.enabled("host_summary"):
    _host_summary_settings = CTX.module("host_summary")
    _host_summary_annotation = _host_summary_settings["annotation"]
    _host_summary_abundance = _host_summary_settings["abundance"]
    if bool(_host_summary_annotation) != bool(_host_summary_abundance):
        raise ConfigError("host_summary compatibility requires both annotation and abundance", code="CFG006")
    if _host_summary_annotation:
        _host_summary_inputs = [
            CTX.data_path(path) for path in (_host_summary_annotation, _host_summary_abundance)
        ]
        _host_summary_args = ["--annotation", _host_summary_inputs[0], "--abundance", _host_summary_inputs[1]]
    else:
        _host_summary_product = CTX.product("abundance_set@1")
        _host_summary_schema = _host_schema_registry(REPO / "schemas")["abundance_set@1"]
        try:
            _host_summary_bundle = _host_member_paths(
                _host_summary_product, _host_summary_schema, CTX.data_path
            )
        except (OSError, KeyError, TypeError, ValueError) as exc:
            raise ConfigError(str(exc), code="CFG022") from exc
        _host_summary_links = [
            CTX.product("host_links@1", name=provider.name).files for provider in CTX.products("host_links@1")
        ]
        # PhaBOX and IMG/VR publish no host_links@1: their host columns come from one feature product each.
        _host_summary_features = {}
        for _host_column in ("phabox_host", "imgvr_host"):
            _host_matches = [
                item
                for item in CTX.products("votu_features@1")
                if any(spec.get("compatibility_name") == _host_column for spec in item.fields.values())
            ]
            if _host_matches:
                try:
                    _host_choice = select_product(_host_matches, "votu_features@1")
                except ValueError as exc:
                    raise ConfigError(str(exc), code="CFG006") from exc
                _host_feature = CTX.product("votu_features@1", name=_host_choice.name)
                _host_summary_features[_host_feature.name] = {
                    "type": _host_feature.kind,
                    **_host_feature.files,
                    "fields": _host_feature.fields,
                }
        if not _host_summary_links and not _host_summary_features:
            raise ConfigError(
                "host_summary needs reported host_links@1 products or a feature product with host columns",
                code="CFG015",
            )
        _host_summary_tables = [
            files["table"] if "table" in files else next(iter(files.values()))
            for files in _host_summary_links
        ]
        _host_summary_inputs = list(_host_summary_bundle.values()) + [
            path for files in _host_summary_links for path in files.values()
        ]
        _host_summary_args = ["--abundance-set", json.dumps(_host_summary_bundle)]
        if _host_summary_tables:
            _host_summary_args.extend(["--links", *_host_summary_tables])
        if _host_summary_features:
            try:
                _host_summary_catalog = _host_bind_catalog(CTX)
            except BindingError as exc:
                raise ConfigError(str(exc), code=getattr(exc, "code", "CFG021")) from exc
            _host_summary_inputs.append(_host_summary_catalog.sequence_file)
            _host_summary_args.extend(["--catalog", _host_summary_catalog.sequence_file])
            if _host_summary_catalog.manifest:
                _host_summary_inputs.append(_host_summary_catalog.manifest)
                _host_summary_args.extend(["--catalog-manifest", _host_summary_catalog.manifest])
            _host_summary_inputs.extend(
                spec[key] for spec in _host_summary_features.values() for key in ("table", "status")
            )
            _host_summary_args.extend(["--features", json.dumps(_host_summary_features, sort_keys=True)])

    rule summarize_reported_hosts:
        input:
            _host_summary_inputs,
        output:
            edges=ensure(CTX.result("host_summary", "host_coupling.tsv"), non_empty=True),
            groups=ensure(CTX.result("host_summary", "host_coupling_aggregates.tsv"), non_empty=True),
        log:
            CTX.log("host_summary", "coupling.log"),
        benchmark:
            CTX.log("host_summary", "coupling.benchmark.tsv")
        conda:
            CTX.env("core-python")
        threads: 1
        resources:
            mem_mb=1024,
            runtime=15,
        params:
            script=str(REPO / "modules/host_summary/scripts/summarize.py"),
            arguments=shlex.join(_host_summary_args),
            outdir=CTX.result("host_summary"),
        shell:
            "python {params.script:q} {params.arguments} --outdir {params.outdir:q} > {log:q} 2>&1"

    CTX.targets.extend(list(rules.summarize_reported_hosts.output))
