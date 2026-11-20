"""Optional read processing; only explicitly enabled rules exist."""

import json

if CTX.enabled("assembly"):
    CTX.targets.extend(CTX.result("assembly", s, "status.json") for s in CTX.samples)
    CTX.targets.append(CTX.result("assembly", "products", "sample_features.status.json"))

    rule assemble_reads:
        input:
            r1=lambda wc: CTX.reads(wc.sample)[0],
            r2=lambda wc: CTX.reads(wc.sample)[1],
        output:
            contigs=CTX.result("assembly", "{sample}", "contigs.fna"),
            status=CTX.result("assembly", "{sample}", "status.json"),
        log:
            CTX.log("assembly", "{sample}", "megahit.log"),
        benchmark:
            CTX.log("assembly", "{sample}", "megahit.benchmark.tsv")
        conda:
            CTX.env("megahit")
        threads: 16
        resources:
            mem_mb=128000,
            runtime=1440,
        params:
            script=str(CTX.repo / "modules/qc/scripts/process.py"),
            out=lambda wc: CTX.result("assembly", wc.sample),
            work=lambda wc: CTX.work("assembly", wc.sample),
            settings=json.dumps(CTX.module("assembly")),
        shell:
            "python {params.script:q} --task assembly --read1 {input.r1:q} --read2 {input.r2:q} "
            "--output {params.out:q} --work {params.work:q} --log {log:q} --threads {threads} "
            "--memory-mb {resources.mem_mb} --settings {params.settings:q}"

    rule publish_assembly_sample_features:
        input:
            contigs=[CTX.contigs(s) for s in CTX.samples],
            statuses=[CTX.result("assembly", s, "status.json") for s in CTX.samples],
        output:
            table=CTX.result("assembly", "products", "sample_features.tsv"),
            status=CTX.result("assembly", "products", "sample_features.status.json"),
        log:
            CTX.log("assembly", "shared", "sample_features.log"),
        benchmark:
            CTX.log("assembly", "shared", "sample_features.benchmark.tsv")
        conda:
            CTX.env("core-python")
        threads: 1
        resources:
            mem_mb=4000,
            runtime=15,
        params:
            script=str(CTX.repo / "modules/assembly/scripts/project_sample_features.py"),
            samples=json.dumps(CTX.samples),
            outdir=CTX.result("assembly", "products"),
        shell:
            "python {params.script:q} --samples {params.samples:q} --contigs {input.contigs:q} "
            "--statuses {input.statuses:q} --outdir {params.outdir:q} > {log:q} 2>&1"
