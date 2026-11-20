"""Independent descriptive reports over saved AMG observations."""

import json
import shlex
from control.product_bindings import bundle_member_paths as _amg_member_paths
from lib.contracts import schema_registry as _amg_schema_registry

if CTX.enabled("amg_summary"):
    _amg_report = CTX.module("amg_summary")
    if not any(_amg_report[mode] for mode in ("context", "tiers", "hosts")):
        raise ConfigError("amg_summary needs at least one report mode", code="CFG006")
    if not _amg_report["amg"]:
        raise ConfigError("amg_summary requires a saved AMG gene evidence table", code="CFG015")
    _amg_report_genes = CTX.data_path(_amg_report["amg"])
    _amg_report_legacy = ("annotation", "abundance", "summary_status", "sources")
    if any(_amg_report[key] for key in _amg_report_legacy):
        if not all(_amg_report[key] for key in _amg_report_legacy):
            raise ConfigError("amg_summary needs all four compatibility inputs", code="CFG006")
        _amg_report_inputs = [CTX.data_path(_amg_report[key]) for key in _amg_report_legacy]
        _amg_report_args = [
            arg
            for key, path in zip(_amg_report_legacy, _amg_report_inputs)
            for arg in ("--" + key.replace("_", "-"), path)
        ]
    else:
        _amg_report_product = CTX.product("abundance_set@1")
        _amg_report_schema = _amg_schema_registry(REPO / "schemas")["abundance_set@1"]
        try:
            _amg_report_bundle = _amg_member_paths(_amg_report_product, _amg_report_schema, CTX.data_path)
        except (OSError, KeyError, TypeError, ValueError) as exc:
            raise ConfigError(str(exc), code="CFG022") from exc
        _amg_report_inputs = list(_amg_report_bundle.values())
        _amg_report_args = ["--abundance-set", json.dumps(_amg_report_bundle)]
    _amg_report_script = str(REPO / "modules/amg_summary/scripts/report.py")

    if _amg_report["context"]:
        if not _amg_report["dramv"]:
            raise ConfigError("amg_summary context needs saved DRAM-v annotations", code="CFG015")

        rule summarize_amg_context:
            input:
                base=_amg_report_inputs,
                genes=_amg_report_genes,
                dramv=CTX.data_path(_amg_report["dramv"]),
            output:
                context=ensure(CTX.result("amg_summary", "amg_context.tsv"), non_empty=True),
                carrier=ensure(CTX.result("amg_summary", "amg_carrier_abundance.tsv"), non_empty=True),
                status=ensure(CTX.result("amg_summary", "amg-context_status.json"), non_empty=True),
            log:
                CTX.log("amg_summary", "context.log"),
            benchmark:
                CTX.log("amg_summary", "context.benchmark.tsv")
            conda:
                CTX.env("core-python")
            threads: 1
            resources:
                mem_mb=1024,
                runtime=15,
            params:
                script=_amg_report_script,
                arguments=shlex.join(_amg_report_args),
                outdir=CTX.result("amg_summary"),
                window=_amg_report["neighbor_window"],
            shell:
                "python {params.script:q} context {params.arguments} --amg {input.genes:q} "
                "--dramv {input.dramv:q} --window {params.window} --outdir {params.outdir:q} > {log:q} 2>&1"

    if _amg_report["tiers"]:

        rule summarize_amg_tiers:
            input:
                base=_amg_report_inputs,
                genes=_amg_report_genes,
            output:
                tiers=ensure(CTX.result("amg_summary", "amg_tier_summary.tsv"), non_empty=True),
                ko=ensure(CTX.result("amg_summary", "amg_ko_summary.tsv"), non_empty=True),
                status=ensure(CTX.result("amg_summary", "amg-summary_status.json"), non_empty=True),
            log:
                CTX.log("amg_summary", "tiers.log"),
            benchmark:
                CTX.log("amg_summary", "tiers.benchmark.tsv")
            conda:
                CTX.env("core-python")
            threads: 1
            resources:
                mem_mb=1024,
                runtime=15,
            params:
                script=_amg_report_script,
                arguments=shlex.join(_amg_report_args),
                outdir=CTX.result("amg_summary"),
            shell:
                "python {params.script:q} tiers {params.arguments} --amg {input.genes:q} "
                "--outdir {params.outdir:q} > {log:q} 2>&1"

    if _amg_report["hosts"]:
        if not _amg_report["host_consensus"]:
            raise ConfigError("amg_summary hosts needs a saved host consensus table", code="CFG015")

        rule summarize_amg_saved_hosts:
            input:
                base=_amg_report_inputs,
                genes=_amg_report_genes,
                hosts=CTX.data_path(_amg_report["host_consensus"]),
            output:
                table=ensure(CTX.result("amg_summary", "amg_host_summary.tsv"), non_empty=True),
                status=ensure(CTX.result("amg_summary", "amg-host_status.json"), non_empty=True),
            log:
                CTX.log("amg_summary", "hosts.log"),
            benchmark:
                CTX.log("amg_summary", "hosts.benchmark.tsv")
            conda:
                CTX.env("core-python")
            threads: 1
            resources:
                mem_mb=1024,
                runtime=15,
            params:
                script=_amg_report_script,
                arguments=shlex.join(_amg_report_args),
                outdir=CTX.result("amg_summary"),
            shell:
                "python {params.script:q} hosts {params.arguments} --amg {input.genes:q} "
                "--host-consensus {input.hosts:q} --outdir {params.outdir:q} > {log:q} 2>&1"

    CTX.targets.extend(
        selected_outputs(
            {
                "summarize_amg_context": _amg_report["context"],
                "summarize_amg_tiers": _amg_report["tiers"],
                "summarize_amg_saved_hosts": _amg_report["hosts"],
            }
        )
    )
