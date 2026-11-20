"""Explicit sample collection and Snakemake-scheduled catalog query shards."""

import json

if CTX.enabled("catalog_quality"):
    _catalog_quality_db = CTX.db("checkv")
    CTX.targets.append(CTX.result("catalog_quality", "status.json"))

    rule assess_catalog_quality:
        input:
            CTX.catalog(),
        output:
            quality=CTX.result("catalog_quality", "quality_summary.tsv"),
            complete=CTX.result("catalog_quality", "complete_genomes.tsv"),
            contamination=CTX.result("catalog_quality", "contamination.tsv"),
            status=CTX.result("catalog_quality", "status.json"),
        log:
            CTX.log("catalog_quality", "shared", "checkv.log"),
        benchmark:
            CTX.log("catalog_quality", "shared", "checkv.benchmark.tsv")
        conda:
            CTX.env("checkv")
        threads: 16
        resources:
            mem_mb=96000,
            runtime=1440,
            sample_slots=1,
        params:
            script=str(CTX.repo / "modules/catalog_quality/scripts/catalog_quality.py"),
            database=_catalog_quality_db,
            out=CTX.result("catalog_quality"),
            work=CTX.work("catalog_quality"),
        shell:
            "python {params.script:q} --input {input:q} --database {params.database:q} --output {params.out:q} "
            "--work {params.work:q} --log {log:q} --threads {threads}"

    rule publish_catalog_quality_features:
        input:
            catalog=CTX.catalog(),
            source=rules.assess_catalog_quality.output.quality,
            status=rules.assess_catalog_quality.output.status,
            regions=rules.assess_catalog_quality.output.contamination,
        output:
            table=CTX.result("catalog_quality", "products", "quality.tsv"),
            status=CTX.result("catalog_quality", "products", "quality.status.json"),
        log:
            CTX.log("catalog_quality", "shared", "features.log"),
        benchmark:
            CTX.log("catalog_quality", "shared", "features.benchmark.tsv")
        conda:
            CTX.env("core-python")
        threads: 1
        resources:
            mem_mb=1024,
            runtime=15,
        params:
            script=str(REPO / "modules/catalog_quality/scripts/products.py"),
        shell:
            "python {params.script:q} --catalog {input.catalog:q} --source {input.source:q} "
            "--source-status {input.status:q} --regions {input.regions:q} --table {output.table:q} "
            "--status {output.status:q} > {log:q} 2>&1"

    CTX.targets.extend(list(rules.publish_catalog_quality_features.output))
