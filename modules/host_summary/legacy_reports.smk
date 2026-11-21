"""Publish the historical report when requested by the compatibility profile."""

if CTX.enabled("result_summary"):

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
