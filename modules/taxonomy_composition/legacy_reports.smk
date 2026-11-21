"""Publish the historical report when requested by the compatibility profile."""

if CTX.enabled("result_summary"):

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
