"""Independent MAG construction, quality, catalog, abundance and annotation."""

import json
from pathlib import Path

if CTX.enabled("mag_quality"):
    if not CTX.enabled("mag_binning") and MAG_QUALITY_SOURCE != "collection":

        rule mag_import_candidates:
            input:
                MAG_EXTERNAL_CANDIDATES,
            output:
                directory(MAG_CANDIDATES),
            log:
                CTX.log("mag_quality", "shared", "import.log"),
            benchmark:
                CTX.log("mag_quality", "shared", "import.benchmark.tsv")
            conda:
                CTX.env("core-python")
            params:
                script=MAG_SCRIPT,
            shell:
                "python {params.script:q} import --source {input:q} --out {output:q} > {log:q} 2>&1"

    rule mag_checkm2:
        input:
            config=MAG_CONFIG,
            genomes=MAG_CANDIDATES,
        output:
            CTX.work("mag", "checkm2", "quality_report.tsv"),
        log:
            CTX.log("mag_quality", "shared", "checkm2.log"),
        benchmark:
            CTX.log("mag_quality", "shared", "checkm2.benchmark.tsv")
        conda:
            CTX.env("checkm2")
        threads: 8
        resources:
            mem_mb=32000,
            runtime=1440,
            sample_slots=1,
        params:
            script=MAG_SCRIPT,
            root=MAG_ROOT,
            out=CTX.work("mag", "checkm2"),
        shell:
            "python {params.script:q} checkm2 --config {input.config:q} --root {params.root:q} --out {params.out:q} --threads {threads} --expected {output:q} > {log:q} 2>&1"

    rule mag_gunc:
        input:
            config=MAG_CONFIG,
            genomes=MAG_CANDIDATES,
        output:
            CTX.work("mag", "gunc", "gunc.tsv"),
        log:
            CTX.log("mag_quality", "shared", "gunc.log"),
        benchmark:
            CTX.log("mag_quality", "shared", "gunc.benchmark.tsv")
        conda:
            CTX.env("gunc")
        threads: 8
        resources:
            mem_mb=32000,
            runtime=1440,
            sample_slots=1,
        params:
            script=MAG_SCRIPT,
            root=MAG_ROOT,
            out=CTX.work("mag", "gunc"),
        shell:
            "python {params.script:q} gunc --config {input.config:q} --root {params.root:q} --out {params.out:q} --threads {threads} --expected {output:q} > {log:q} 2>&1"

    rule mag_select:
        input:
            config=MAG_CONFIG,
            checkm=rules.mag_checkm2.output,
            gunc=rules.mag_gunc.output,
            genomes=MAG_CANDIDATES,
            audit=(
                list(rules.mag_refinem.output)
                if CTX.enabled("mag_binning") and CTX.module("mag_binning")["refinem_audit"]
                else []
            ),
        output:
            genomes=directory(CTX.work("mag", "select", "bins")),
            quality=CTX.work("mag", "select", "mag_quality.tsv"),
            info=CTX.work("mag", "select", "genomeInfo.csv"),
            status=CTX.work("mag", "select", "status.json"),
        log:
            CTX.log("mag_quality", "shared", "selection.log"),
        benchmark:
            CTX.log("mag_quality", "shared", "selection.benchmark.tsv")
        conda:
            CTX.env("core-python")
        params:
            script=MAG_SCRIPT,
            root=MAG_ROOT,
            out=CTX.work("mag", "select"),
        shell:
            "python {params.script:q} select --config {input.config:q} --root {params.root:q} --out {params.out:q} --expected {output:q} > {log:q} 2>&1"

    rule mag_quality_delivery:
        input:
            quality=rules.mag_select.output.quality,
            status=rules.mag_select.output.status,
            genomes=rules.mag_select.output.genomes,
        output:
            quality=MAG_QUALITY,
            status=CTX.result("mag_quality", "status.json"),
            genomes=directory(CTX.result("mag_quality", "genomes")),
        log:
            CTX.log("mag_quality", "shared", "delivery.log"),
        benchmark:
            CTX.log("mag_quality", "shared", "delivery.benchmark.tsv")
        conda:
            CTX.env("core-python")
        params:
            script=MAG_SCRIPT,
        shell:
            "python {params.script:q} publish --source {input.genomes:q} --out {output.genomes:q} > {log:q} 2>&1; cp {input.quality:q} {output.quality:q}; cp {input.status:q} {output.status:q}"

    CTX.targets.extend(list(rules.mag_quality_delivery.output))
