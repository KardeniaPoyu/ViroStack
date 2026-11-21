"""Publish the historical report when requested by the compatibility profile."""

if CTX.enabled("result_summary"):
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
            raise ValueError("Selected AMG extension requires amg_evidence or an explicit AMG genes table")
    _ext_dramv = None
    if _virome_ext["amg_context"]:
        _ext_dramv = CTX.dramv_annotations()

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
