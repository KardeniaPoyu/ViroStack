"""Optional read processing; only explicitly enabled rules exist."""

import json

if CTX.enabled("host_filter"):
    _host_reference = CTX.data_path(CTX.module("host_filter")["reference"])
    CTX.targets.extend(CTX.result("host_filter", s, "status.json") for s in CTX.samples)

    rule host_filter_reads:
        input:
            r1=lambda wc: CTX.reads(wc.sample, before="host_filter")[0],
            r2=lambda wc: CTX.reads(wc.sample, before="host_filter")[1],
            reference=_host_reference,
        output:
            r1=CTX.result("host_filter", "{sample}", "reads_1.fq.gz"),
            r2=CTX.result("host_filter", "{sample}", "reads_2.fq.gz"),
            status=CTX.result("host_filter", "{sample}", "status.json"),
        log:
            CTX.log("host_filter", "{sample}", "bwa.log"),
        benchmark:
            CTX.log("host_filter", "{sample}", "bwa.benchmark.tsv")
        conda:
            CTX.env("bwa")
        threads: 8
        resources:
            mem_mb=16000,
            runtime=240,
        params:
            script=str(CTX.repo / "modules/qc/scripts/process.py"),
            out=lambda wc: CTX.result("host_filter", wc.sample),
            work=lambda wc: CTX.work("host_filter", wc.sample),
            settings=json.dumps(CTX.module("host_filter")),
        shell:
            "python {params.script:q} --task host_filter --read1 {input.r1:q} --read2 {input.r2:q} "
            "--reference {input.reference:q} --output {params.out:q} --work {params.work:q} "
            "--log {log:q} --threads {threads} --settings {params.settings:q}"
