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
        conda:
            CTX.env("bwa")
        threads: 8
        resources:
            mem_mb=16000,
            runtime=240,
        params:
            script=CTX.script("reads/process.py"),
            out=lambda wc: CTX.result("host_filter", wc.sample),
            work=lambda wc: CTX.work("host_filter", wc.sample),
            settings=json.dumps(CTX.module("host_filter")),
        shell:
            "python {params.script:q} --task host_filter --read1 {input.r1:q} --read2 {input.r2:q} "
            "--reference {input.reference:q} --output {params.out:q} --work {params.work:q} "
            "--log {log:q} --threads {threads} --settings {params.settings:q}"


if CTX.enabled("assembly"):
    CTX.targets.extend(CTX.result("assembly", s, "status.json") for s in CTX.samples)

    rule assemble_reads:
        input:
            r1=lambda wc: CTX.reads(wc.sample)[0],
            r2=lambda wc: CTX.reads(wc.sample)[1],
        output:
            contigs=CTX.result("assembly", "{sample}", "contigs.fna"),
            status=CTX.result("assembly", "{sample}", "status.json"),
        log:
            CTX.log("assembly", "{sample}", "megahit.log"),
        conda:
            CTX.env("megahit")
        threads: 16
        resources:
            mem_mb=128000,
            runtime=1440,
        params:
            script=CTX.script("reads/process.py"),
            out=lambda wc: CTX.result("assembly", wc.sample),
            work=lambda wc: CTX.work("assembly", wc.sample),
            settings=json.dumps(CTX.module("assembly")),
        shell:
            "python {params.script:q} --task assembly --read1 {input.r1:q} --read2 {input.r2:q} "
            "--output {params.out:q} --work {params.work:q} --log {log:q} --threads {threads} "
            "--memory-mb {resources.mem_mb} --settings {params.settings:q}"
