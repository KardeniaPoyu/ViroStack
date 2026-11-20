"""Optional read processing; only explicitly enabled rules exist."""

import json

if CTX.enabled("qc"):
    CTX.targets.extend(CTX.result("qc", s, "status.json") for s in CTX.samples)
    CTX.targets.append(CTX.result("qc", "products", "sample_features.status.json"))

    rule qc_reads:
        input:
            r1=lambda wc: CTX.reads(wc.sample, before="qc")[0],
            r2=lambda wc: CTX.reads(wc.sample, before="qc")[1],
        output:
            r1=CTX.result("qc", "{sample}", "reads_1.fq.gz"),
            r2=CTX.result("qc", "{sample}", "reads_2.fq.gz"),
            json=CTX.result("qc", "{sample}", "fastp.json"),
            html=CTX.result("qc", "{sample}", "fastp.html"),
            status=CTX.result("qc", "{sample}", "status.json"),
        log:
            CTX.log("qc", "{sample}", "fastp.log"),
        benchmark:
            CTX.log("qc", "{sample}", "fastp.benchmark.tsv")
        conda:
            CTX.env("fastp")
        threads: 4
        resources:
            mem_mb=4000,
            runtime=120,
        params:
            script=str(CTX.repo / "modules/qc/scripts/process.py"),
            out=lambda wc: CTX.result("qc", wc.sample),
            work=lambda wc: CTX.work("qc", wc.sample),
            settings=json.dumps(CTX.module("qc")),
        shell:
            "python {params.script:q} --task qc --read1 {input.r1:q} --read2 {input.r2:q} "
            "--output {params.out:q} --work {params.work:q} --log {log:q} --threads {threads} --settings {params.settings:q}"

    rule publish_qc_sample_features:
        input:
            reports=[CTX.result("qc", s, "fastp.json") for s in CTX.samples],
            statuses=[CTX.result("qc", s, "status.json") for s in CTX.samples],
        output:
            table=CTX.result("qc", "products", "sample_features.tsv"),
            status=CTX.result("qc", "products", "sample_features.status.json"),
        log:
            CTX.log("qc", "shared", "sample_features.log"),
        benchmark:
            CTX.log("qc", "shared", "sample_features.benchmark.tsv")
        conda:
            CTX.env("core-python")
        threads: 1
        resources:
            mem_mb=128,
            runtime=5,
        params:
            script=str(CTX.repo / "modules/qc/scripts/project_sample_features.py"),
            samples=json.dumps(CTX.samples),
            outdir=CTX.result("qc", "products"),
        shell:
            "python {params.script:q} --samples {params.samples:q} --reports {input.reports:q} "
            "--statuses {input.statuses:q} --outdir {params.outdir:q} > {log:q} 2>&1"
