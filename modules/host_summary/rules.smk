"""Descriptive aggregation of saved host evidence and an abundance set."""

import json
import shlex
from control.product_bindings import bundle_member_paths as _host_member_paths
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
        if not _host_summary_links:
            raise ConfigError("host_summary needs reported host_links@1 products", code="CFG015")
        _host_summary_tables = [
            files["table"] if "table" in files else next(iter(files.values()))
            for files in _host_summary_links
        ]
        _host_summary_inputs = list(_host_summary_bundle.values()) + [
            path for files in _host_summary_links for path in files.values()
        ]
        _host_summary_args = [
            "--abundance-set",
            json.dumps(_host_summary_bundle),
            "--links",
            *_host_summary_tables,
        ]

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
