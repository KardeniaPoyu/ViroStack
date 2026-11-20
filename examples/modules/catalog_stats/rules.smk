"""Report base composition as a catalog-bound feature product."""

if CTX.enabled("catalog_stats"):

    rule catalog_stats:
        input:
            catalog=CTX.input_product("viral_catalog"),
        output:
            table=ensure(CTX.result("catalog_stats", "composition.tsv"), non_empty=True),
            status=ensure(CTX.result("catalog_stats", "status.json"), non_empty=True),
        log:
            CTX.log("catalog_stats", "compute.log"),
        benchmark:
            CTX.log("catalog_stats", "compute.benchmark.tsv")
        conda:
            CTX.env("core-python")
        params:
            script=str(REPO / "modules/catalog_stats/scripts/compute.py"),
        shell:
            "python {params.script:q} --catalog {input.catalog:q} --table {output.table:q} "
            "--status {output.status:q} > {log:q} 2>&1"

    CTX.targets.extend(list(rules.catalog_stats.output))
