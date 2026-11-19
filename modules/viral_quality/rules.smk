"""Selected viral callers and optional CheckV quality processing."""

import json
import shlex

if CTX.enabled("viral_quality"):
    # inputs.viral_candidates names no sample: not one sample's candidates (CFG015, audit V50).
    CTX.per_sample_candidates("viral_quality")
    _quality_db = CTX.db("checkv")
    CTX.targets.extend(CTX.result("viral_quality", s, "status.json") for s in CTX.samples)

    rule assess_viral_quality:
        input:
            fasta=lambda wc: CTX.candidates(wc.sample),
            provenance=lambda wc: (
                [CTX.result("viral_detection", wc.sample, "sources.tsv")]
                if CTX.enabled("viral_detection")
                else []
            ),
        output:
            community=CTX.result("viral_quality", "{sample}", "community.fna"),
            genome=CTX.result("viral_quality", "{sample}", "genome_quality.fna"),
            uncertain=CTX.result("viral_quality", "{sample}", "uncertain.fna"),
            quality=CTX.result("viral_quality", "{sample}", "quality_summary.tsv"),
            region_quality=CTX.result("viral_quality", "{sample}", "region_quality_summary.tsv"),
            decisions=CTX.result("viral_quality", "{sample}", "decisions.tsv"),
            viruses=CTX.result("viral_quality", "{sample}", "viruses.fna"),
            proviruses=CTX.result("viral_quality", "{sample}", "proviruses.fna"),
            status=CTX.result("viral_quality", "{sample}", "status.json"),
        log:
            CTX.log("viral_quality", "{sample}", "checkv.log"),
        benchmark:
            CTX.log("viral_quality", "{sample}", "checkv.benchmark.tsv")
        conda:
            CTX.env("checkv")
        threads: 8
        resources:
            mem_mb=32000,
            runtime=720,
            sample_slots=1,
        params:
            script=CTX.script("catalogs/quality.py"),
            database=_quality_db,
            source=lambda wc: (
                shlex.join(["--provenance", CTX.result("viral_detection", wc.sample, "sources.tsv")])
                if CTX.enabled("viral_detection")
                else ""
            ),
            out=lambda wc: CTX.result("viral_quality", wc.sample),
            work=lambda wc: CTX.work("viral_quality", wc.sample),
            settings=json.dumps(CTX.module("viral_quality")),
        shell:
            "python {params.script:q} --input {input.fasta:q} {params.source} --database {params.database:q} "
            "--output {params.out:q} --work {params.work:q} --log {log:q} --threads {threads} --settings {params.settings:q}"
