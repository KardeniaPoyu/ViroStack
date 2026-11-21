"""Publish the historical report when requested by the compatibility profile."""

if CTX.enabled("result_summary"):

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
