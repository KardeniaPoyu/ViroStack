"""Publish the historical report when requested by the compatibility profile."""

if CTX.enabled("result_summary"):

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
