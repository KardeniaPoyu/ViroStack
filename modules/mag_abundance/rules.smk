"""Independent MAG construction, quality, catalog, abundance and annotation."""

import json
from pathlib import Path

if CTX.enabled("mag_abundance"):
    if not CTX.samples:
        raise ValueError("mag_abundance requires samples with paired reads")
    MAG_ABUNDANCE_METHODS = CTX.module("mag_abundance")["methods"]
    if not MAG_ABUNDANCE_METHODS or not set(MAG_ABUNDANCE_METHODS) <= {
        "relative_abundance",
        "mean",
        "covered_fraction",
    }:
        raise ValueError("mag_abundance.methods must select supported native metrics")

    rule mag_abundance_sample:
        input:
            config=MAG_CONFIG,
            genomes=MAG_REPRESENTATIVES,
            r1=lambda wc: MAG_READS[wc.sample][0],
            r2=lambda wc: MAG_READS[wc.sample][1],
        output:
            CTX.result("mag_abundance", "{sample}", "abundance.tsv"),
        log:
            CTX.log("mag_abundance", "{sample}", "coverm.log"),
        benchmark:
            CTX.log("mag_abundance", "{sample}", "coverm.benchmark.tsv")
        conda:
            CTX.env("coverm")
        threads: 8
        resources:
            mem_mb=32000,
            runtime=1440,
            sample_slots=1,
        params:
            script=MAG_SCRIPT,
            root=MAG_ROOT,
            out=lambda wc: CTX.result("mag_abundance", wc.sample),
        shell:
            "python {params.script:q} abundance --config {input.config:q} --root {params.root:q} --out {params.out:q} --threads {threads} --key {wildcards.sample:q} --expected {output:q} > {log:q} 2>&1"

    CTX.targets.extend(expand(CTX.result("mag_abundance", "{sample}", "abundance.tsv"), sample=CTX.samples))


if CTX.enabled("mag_abundance"):
    _mag_abundance_paths = expand(
        CTX.result("mag_abundance", "{sample}", "abundance.tsv"), sample=CTX.samples
    )

    rule mag_abundance_long:
        input:
            _mag_abundance_paths,
        output:
            table=CTX.result("mag_abundance", "mag_abundance.tsv"),
            provenance=CTX.result("mag_abundance", "mag_abundance.provenance.json"),
        log:
            CTX.log("mag_abundance", "shared", "long.log"),
        benchmark:
            CTX.log("mag_abundance", "shared", "long.benchmark.tsv")
        conda:
            CTX.env("core-python")
        params:
            script=CTX.script("integration/mag_deliver.py"),
            inputs=json.dumps({"paths": _mag_abundance_paths}),
        shell:
            "python {params.script:q} abundance --inputs {params.inputs:q} --output {output.table:q} --provenance {output.provenance:q} > {log:q} 2>&1"

    CTX.targets.extend(list(rules.mag_abundance_long.output))

    rule publish_mag_abundance_sample_receipt:
        input:
            _mag_abundance_paths,
        output:
            status=ensure(CTX.result("mag_abundance", "mag_abundance.status.json"), non_empty=True),
        log:
            CTX.log("mag_abundance", "shared", "sample_receipt.log"),
        benchmark:
            CTX.log("mag_abundance", "shared", "sample_receipt.benchmark.tsv")
        conda:
            CTX.env("core-python")
        params:
            script=str(CTX.repo / "modules/mag_abundance/scripts/publish_sample_receipt.py"),
        shell:
            "python {params.script:q} --tables {input:q} --status {output.status:q} > {log:q} 2>&1"

    CTX.targets.extend(list(rules.publish_mag_abundance_sample_receipt.output))
