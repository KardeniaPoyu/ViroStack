"""Optional computational extensions, each independently selected by configuration."""

from pathlib import Path
import csv
import json
import re

EXT_SCRIPT = CTX.script("extensions/operations.py")

if CTX.enabled("microdiversity"):
    MICRO_SETTINGS = CTX.module("microdiversity")
    MICRO_CATALOG = CTX.catalog()
    MICRO_READS = {s: CTX.reads(s) for s in CTX.samples}
    if not MICRO_READS:
        raise ValueError("microdiversity requires paired reads and a viral catalog")
    MICRO_INDEX = CTX.work("microdiversity", "index", "catalog")

    rule microdiversity_reference:
        input:
            MICRO_CATALOG,
        output:
            CTX.work("microdiversity", "reference.fna"),
        log:
            CTX.log("microdiversity", "shared", "reference.log"),
        benchmark:
            CTX.log("microdiversity", "shared", "reference.benchmark.tsv")
        conda:
            CTX.env("core-python")
        params:
            script=EXT_SCRIPT,
        shell:
            "python {params.script:q} stage-fasta --input {input:q} --out {output:q} > {log:q} 2>&1"

    rule microdiversity_index:
        input:
            rules.microdiversity_reference.output,
        output:
            directory(CTX.work("microdiversity", "index")),
        log:
            CTX.log("microdiversity", "shared", "index.log"),
        benchmark:
            CTX.log("microdiversity", "shared", "index.benchmark.tsv")
        conda:
            CTX.env("bowtie2")
        threads: 8
        resources:
            mem_mb=16000,
            runtime=240,
            sample_slots=1,
        params:
            script=EXT_SCRIPT,
        shell:
            "python {params.script:q} bowtie-index --input {input:q} --out {output:q} --threads {threads} > {log:q} 2>&1"

    rule microdiversity_mapping:
        input:
            index=rules.microdiversity_index.output,
            r1=lambda wc: MICRO_READS[wc.sample][0],
            r2=lambda wc: MICRO_READS[wc.sample][1],
        output:
            bam=CTX.result("microdiversity", "{sample}", "reads.bam"),
            bai=CTX.result("microdiversity", "{sample}", "reads.bam.bai"),
        log:
            CTX.log("microdiversity", "{sample}", "mapping.log"),
        benchmark:
            CTX.log("microdiversity", "{sample}", "mapping.benchmark.tsv")
        conda:
            CTX.env("bowtie2")
        threads: 8
        resources:
            mem_mb=24000,
            runtime=1440,
            sample_slots=1,
        params:
            prefix=MICRO_INDEX,
            map_threads=lambda wc, threads: max(1, threads - 3),
        shell:
            "bowtie2 -p {params.map_threads} -x {params.prefix:q} -1 {input.r1:q} -2 {input.r2:q} --no-unal 2> {log:q} | samtools sort -@ 2 -m 2G -o {output.bam:q} - 2>> {log:q}; samtools index {output.bam:q} 2>> {log:q}"

    rule microdiversity_profile:
        input:
            bam=rules.microdiversity_mapping.output.bam,
            bai=rules.microdiversity_mapping.output.bai,
            catalog=rules.microdiversity_reference.output,
        output:
            CTX.result("microdiversity", "{sample}", "profile", "output", "profile_scaffold_info.tsv"),
        log:
            CTX.log("microdiversity", "{sample}", "instrain.log"),
        benchmark:
            CTX.log("microdiversity", "{sample}", "instrain.benchmark.tsv")
        conda:
            CTX.env("instrain")
        threads: 8
        resources:
            mem_mb=48000,
            runtime=1440,
            sample_slots=1,
        params:
            out=lambda wc: CTX.result("microdiversity", wc.sample, "profile"),
            coverage=MICRO_SETTINGS["min_coverage"],
        shell:
            "inStrain profile {input.bam:q} {input.catalog:q} -o {params.out:q} -p {threads} --min_cov {params.coverage} --skip_plot_generation > {log:q} 2>&1"

    CTX.targets.extend(
        expand(
            CTX.result("microdiversity", "{sample}", "profile", "output", "profile_scaffold_info.tsv"),
            sample=CTX.samples,
        )
    )
    if MICRO_SETTINGS["compare"]:
        if len(CTX.samples) < 2:
            raise ValueError("microdiversity.compare requires at least two samples")
        MICRO_COMPARE_SCAFFOLDS = (
            CTX.data_path(MICRO_SETTINGS["compare_scaffolds"])
            if MICRO_SETTINGS.get("compare_scaffolds")
            else None
        )

        rule microdiversity_compare:
            input:
                profiles=expand(
                    CTX.result(
                        "microdiversity", "{sample}", "profile", "output", "profile_scaffold_info.tsv"
                    ),
                    sample=CTX.samples,
                ),
                scaffolds=[MICRO_COMPARE_SCAFFOLDS] if MICRO_COMPARE_SCAFFOLDS else [],
            output:
                CTX.result("microdiversity", "comparison", "output", "comparison_comparisonsTable.tsv"),
            log:
                CTX.log("microdiversity", "shared", "compare.log"),
            benchmark:
                CTX.log("microdiversity", "shared", "compare.benchmark.tsv")
            conda:
                CTX.env("instrain")
            threads: 8
            resources:
                mem_mb=64000,
                runtime=2880,
                sample_slots=1,
            params:
                profiles=[CTX.result("microdiversity", s, "profile") for s in CTX.samples],
                out=CTX.result("microdiversity", "comparison"),
                # inStrain 1.12.0 compare takes -c/--min_cov (default 5) from its variant-calling options.
                coverage=MICRO_SETTINGS["min_coverage"],
                extra=f"--scaffolds {shlex.quote(MICRO_COMPARE_SCAFFOLDS)}" if MICRO_COMPARE_SCAFFOLDS else "",
            shell:
                "inStrain compare -i {params.profiles:q} -o {params.out:q} -p {threads} --min_cov {params.coverage} {params.extra} > {log:q} 2>&1"

        CTX.targets.extend(list(rules.microdiversity_compare.output))
