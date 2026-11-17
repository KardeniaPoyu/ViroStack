"""Optional read processing; only explicitly enabled rules exist."""

import json

if CTX.enabled("qc"):
    CTX.targets.extend(CTX.result("qc", s, "status.json") for s in CTX.samples)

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
            script=CTX.script("reads/process.py"),
            out=lambda wc: CTX.result("qc", wc.sample),
            work=lambda wc: CTX.work("qc", wc.sample),
            settings=json.dumps(CTX.module("qc")),
        shell:
            "python {params.script:q} --task qc --read1 {input.r1:q} --read2 {input.r2:q} "
            "--output {params.out:q} --work {params.work:q} --log {log:q} --threads {threads} --settings {params.settings:q}"
