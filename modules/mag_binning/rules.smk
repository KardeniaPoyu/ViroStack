"""Independent MAG construction, quality, catalog, abundance and annotation."""

import json
from pathlib import Path

if CTX.enabled("mag_binning"):

    rule mag_reference:
        input:
            config=MAG_CONFIG,
            assemblies=list(MAG_ASSEMBLIES.values()),
        output:
            fasta=CTX.work("mag", "reference", "contigs.fa"),
            cut=CTX.work("mag", "reference", "cut.fa"),
            bed=CTX.work("mag", "reference", "cut.bed"),
            sources=CTX.work("mag", "reference", "contig_sources.tsv"),
            indices=multiext(
                CTX.work("mag", "reference", "contigs.fa"), ".amb", ".ann", ".bwt", ".pac", ".sa"
            ),
        log:
            CTX.log("mag_binning", "shared", "reference.log"),
        benchmark:
            CTX.log("mag_binning", "shared", "reference.benchmark.tsv")
        conda:
            CTX.env("mag-binning")
        threads: 16
        resources:
            mem_mb=32000,
            runtime=240,
            sample_slots=1,
        params:
            script=MAG_SCRIPT,
            root=MAG_ROOT,
            out=CTX.work("mag", "reference"),
        shell:
            "python {params.script:q} reference --config {input.config:q} --root {params.root:q} --out {params.out:q} --threads {threads} --expected {output:q} > {log:q} 2>&1"

    rule mag_mapping:
        input:
            config=MAG_CONFIG,
            reference=rules.mag_reference.output,
            r1=lambda wc: MAG_READS[wc.sample][0],
            r2=lambda wc: MAG_READS[wc.sample][1],
        output:
            bam=CTX.work("mag", "mapping", "{sample}", "reads.bam"),
            bai=CTX.work("mag", "mapping", "{sample}", "reads.bam.bai"),
        log:
            CTX.log("mag_binning", "{sample}", "mapping.log"),
        benchmark:
            CTX.log("mag_binning", "{sample}", "mapping.benchmark.tsv")
        conda:
            CTX.env("mag-binning")
        threads: 16
        resources:
            mem_mb=32000,
            runtime=1440,
            sample_slots=1,
        params:
            script=MAG_SCRIPT,
            root=MAG_ROOT,
            out=lambda wc: CTX.work("mag", "mapping", wc.sample),
        shell:
            "python {params.script:q} mapping --config {input.config:q} --root {params.root:q} --out {params.out:q} --threads {threads} --key {wildcards.sample:q} --expected {output:q} > {log:q} 2>&1"

    rule mag_coverage:
        input:
            config=MAG_CONFIG,
            reference=rules.mag_reference.output,
            bams=expand(CTX.work("mag", "mapping", "{sample}", "reads.bam"), sample=MAG_COVERAGE),
            indices=expand(CTX.work("mag", "mapping", "{sample}", "reads.bam.bai"), sample=MAG_COVERAGE),
        output:
            metabat=CTX.work("mag", "coverage", "metabat.tsv"),
            concoct=CTX.work("mag", "coverage", "concoct.tsv"),
            maxbin=CTX.work("mag", "coverage", "maxbin_abund_list.txt"),
            matrix=CTX.work("mag", "coverage", "contig_coverage_matrix.tsv"),
            abund=expand(CTX.work("mag", "coverage", "{sample}.abund"), sample=MAG_COVERAGE),
        log:
            CTX.log("mag_binning", "shared", "coverage.log"),
        benchmark:
            CTX.log("mag_binning", "shared", "coverage.benchmark.tsv")
        conda:
            CTX.env("mag-binning")
        threads: 16
        resources:
            mem_mb=32000,
            runtime=720,
            sample_slots=1,
        params:
            script=MAG_SCRIPT,
            root=MAG_ROOT,
            out=CTX.work("mag", "coverage"),
        shell:
            "python {params.script:q} coverage --config {input.config:q} --root {params.root:q} --out {params.out:q} --threads {threads} --expected {output:q} > {log:q} 2>&1"

    rule mag_binner:
        input:
            config=MAG_CONFIG,
            reference=rules.mag_reference.output,
            coverage=rules.mag_coverage.output,
        output:
            CTX.work("mag", "binning", "{binner}", "contigs2bin.tsv"),
        log:
            CTX.log("mag_binning", "shared", "{binner}.log"),
        benchmark:
            CTX.log("mag_binning", "shared", "{binner}.benchmark.tsv")
        wildcard_constraints:
            binner="metabat2|concoct|maxbin2",
        conda:
            CTX.env("mag-binning")
        threads: 16
        resources:
            mem_mb=64000,
            runtime=2880,
            sample_slots=1,
        params:
            script=MAG_SCRIPT,
            root=MAG_ROOT,
            out=lambda wc: CTX.work("mag", "binning", wc.binner),
        shell:
            "python {params.script:q} binning --config {input.config:q} --root {params.root:q} --out {params.out:q} --threads {threads} --key {wildcards.binner:q} --expected {output:q} > {log:q} 2>&1"

    rule mag_ensemble:
        input:
            config=MAG_CONFIG,
            reference=rules.mag_reference.output,
            assignments=expand(
                CTX.work("mag", "binning", "{binner}", "contigs2bin.tsv"),
                binner=["metabat2", "concoct", "maxbin2"],
            ),
        output:
            genomes=directory(CTX.work("mag", "dastool", "bins")),
            mapping=CTX.work("mag", "dastool", "contig_to_bin.tsv"),
        log:
            CTX.log("mag_binning", "shared", "dastool.log"),
        benchmark:
            CTX.log("mag_binning", "shared", "dastool.benchmark.tsv")
        conda:
            CTX.env("mag-binning")
        threads: 16
        resources:
            mem_mb=64000,
            runtime=1440,
            sample_slots=1,
        params:
            script=MAG_SCRIPT,
            root=MAG_ROOT,
            out=CTX.work("mag", "dastool"),
        shell:
            "python {params.script:q} dastool --config {input.config:q} --root {params.root:q} --out {params.out:q} --threads {threads} --expected {output:q} > {log:q} 2>&1"

    if CTX.module("mag_binning")["refinem_audit"]:

        rule mag_refinem:
            input:
                config=MAG_CONFIG,
                reference=rules.mag_reference.output,
                genomes=rules.mag_ensemble.output.genomes,
                bams=expand(CTX.work("mag", "mapping", "{sample}", "reads.bam"), sample=MAG_COVERAGE),
                indices=expand(CTX.work("mag", "mapping", "{sample}", "reads.bam.bai"), sample=MAG_COVERAGE),
            output:
                stats=CTX.work("mag", "refinem", "stats", "scaffold_stats.tsv"),
                outliers=CTX.work("mag", "refinem", "outliers", "outliers.tsv"),
            log:
                CTX.log("mag_binning", "shared", "refinem.log"),
            benchmark:
                CTX.log("mag_binning", "shared", "refinem.benchmark.tsv")
            conda:
                CTX.env("refinem")
            threads: 16
            resources:
                mem_mb=64000,
                runtime=240,
                sample_slots=1,
            params:
                script=MAG_SCRIPT,
                root=MAG_ROOT,
                out=CTX.work("mag", "refinem"),
            shell:
                "python {params.script:q} refinem --config {input.config:q} --root {params.root:q} --out {params.out:q} --threads {threads} --expected {output:q} > {log:q} 2>&1"

        # mag_select reads the work tables; the run delivers copies under results/, where a stage owns them.
        rule mag_refinem_delivery:
            input:
                stats=rules.mag_refinem.output.stats,
                outliers=rules.mag_refinem.output.outliers,
            output:
                stats=CTX.result("mag_binning", "refinem", "scaffold_stats.tsv"),
                outliers=CTX.result("mag_binning", "refinem", "outliers.tsv"),
            log:
                CTX.log("mag_binning", "shared", "refinem_delivery.log"),
            benchmark:
                CTX.log("mag_binning", "shared", "refinem_delivery.benchmark.tsv")
            conda:
                CTX.env("core-python")
            shell:
                "(cp {input.stats:q} {output.stats:q} && cp {input.outliers:q} {output.outliers:q}) > {log:q} 2>&1"

    CTX.targets.extend(selected_outputs({"mag_refinem_delivery": CTX.module("mag_binning")["refinem_audit"]}))

    rule mag_binning_delivery:
        input:
            genomes=rules.mag_ensemble.output.genomes,
            mapping=rules.mag_ensemble.output.mapping,
        output:
            genomes=directory(CTX.result("mag_binning", "genomes")),
            mapping=CTX.result("mag_binning", "contig_to_bin.tsv"),
        log:
            CTX.log("mag_binning", "shared", "delivery.log"),
        benchmark:
            CTX.log("mag_binning", "shared", "delivery.benchmark.tsv")
        conda:
            CTX.env("core-python")
        params:
            script=MAG_SCRIPT,
        shell:
            "python {params.script:q} publish --source {input.genomes:q} --out {output.genomes:q} > {log:q} 2>&1; cp {input.mapping:q} {output.mapping:q}"

    CTX.targets.extend(list(rules.mag_binning_delivery.output))
