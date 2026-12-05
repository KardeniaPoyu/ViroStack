"""Optional computational extensions, each independently selected by configuration."""

from pathlib import Path
import csv
import json
import re

EXT_SCRIPT = CTX.script("extensions/operations.py")

if CTX.enabled("microbial_profiles"):
    PROFILE_SETTINGS = CTX.module("microbial_profiles")
    PROFILE_TOOLS = PROFILE_SETTINGS["tools"]
    if not any(PROFILE_TOOLS.values()):
        raise ValueError("microbial_profiles enabled without a selected tool")
    if not CTX.samples:
        raise ValueError("microbial_profiles requires a sample table with paired reads")
    PROFILE_READS = {s: CTX.reads(s) for s in CTX.samples}
    if PROFILE_TOOLS["kraken2"]:
        KRAKEN_DATABASE = CTX.db("kraken2")
        KRAKEN_RANK = PROFILE_SETTINGS["kraken_taxonomy_rank"].strip().upper()
        if KRAKEN_RANK not in ("D", "P", "C", "O", "F", "G", "S"):
            raise ValueError("microbial_profiles.kraken_taxonomy_rank must be D/P/C/O/F/G/S")
        CTX.targets.extend(
            expand(CTX.result("microbial_profiles", "kraken2", "{sample}.report.tsv"), sample=CTX.samples)
        )

        rule microbial_kraken2:
            input:
                r1=lambda wc: PROFILE_READS[wc.sample][0],
                r2=lambda wc: PROFILE_READS[wc.sample][1],
            output:
                report=CTX.result("microbial_profiles", "kraken2", "{sample}.report.tsv"),
                classified=CTX.result("microbial_profiles", "kraken2", "{sample}.classified.tsv"),
            log:
                CTX.log("microbial_profiles", "{sample}", "kraken2.log"),
            benchmark:
                CTX.log("microbial_profiles", "{sample}", "kraken2.benchmark.tsv")
            conda:
                CTX.env("kraken2")
            threads: 8
            resources:
                mem_mb=32000,
                runtime=720,
                sample_slots=1,
            params:
                database=KRAKEN_DATABASE,
                confidence=PROFILE_SETTINGS["kraken_confidence"],
            shell:
                "kraken2 --db {params.database:q} --threads {threads} --confidence {params.confidence} --paired --report {output.report:q} --output {output.classified:q} {input.r1:q} {input.r2:q} > {log:q} 2>&1"

        rule microbial_kraken2_summary:
            input:
                reports=expand(
                    CTX.result("microbial_profiles", "kraken2", "{sample}.report.tsv"), sample=CTX.samples
                ),
            output:
                merged=CTX.result("microbial_profiles", "kraken2", "kraken2_report_merged.tsv"),
                taxonomy=CTX.result("microbial_profiles", "kraken2", "kraken2_taxonomy_table.tsv"),
                totals=CTX.result("microbial_profiles", "kraken2", "kraken2_sample_totals.tsv"),
            log:
                CTX.log("microbial_profiles", "shared", "kraken2_summary.log"),
            benchmark:
                CTX.log("microbial_profiles", "shared", "kraken2_summary.benchmark.tsv")
            conda:
                CTX.env("core-python")
            resources:
                mem_mb=16000,
                runtime=60,
                sample_slots=1,
            params:
                script=str(CTX.repo / "modules/microbial_profiles/scripts/kraken_summary.py"),
                samples=CTX.samples,
                rank=KRAKEN_RANK,
            shell:
                # kraken2 runs with --paired (rule microbial_kraken2): every count is a read pair.
                "python {params.script:q} --samples {params.samples:q} --reports {input.reports:q} --rank {params.rank:q} --merged {output.merged:q} --taxonomy {output.taxonomy:q} --totals {output.totals:q} --count-unit read_pairs > {log:q} 2>&1"

        rule publish_microbial_taxonomy_receipt:
            input:
                rules.microbial_kraken2_summary.output.taxonomy,
            output:
                CTX.result("microbial_profiles", "kraken2", "kraken2_taxonomy_table.tsv.table.json"),
            log:
                CTX.log("microbial_profiles", "shared", "taxonomy_receipt.log"),
            benchmark:
                CTX.log("microbial_profiles", "shared", "taxonomy_receipt.benchmark.tsv"),
            conda:
                CTX.env("core-python")
            resources:
                mem_mb=128,
                runtime=5,
            params:
                script=CTX.script("lib/saved_table_receipt.py"),
            shell:
                "python {params.script:q} publish --kind kraken2_taxonomy --table {input:q} "
                "--receipt {output:q} > {log:q} 2>&1"

    if PROFILE_TOOLS["metaphlan"] or PROFILE_TOOLS["humann"]:
        METAPHLAN_DATABASE = CTX.db("metaphlan")
        METAPHLAN_INDEX = PROFILE_SETTINGS.get("metaphlan_index")
        if not METAPHLAN_INDEX:
            raise ValueError(
                "microbial_profiles.metaphlan_index must match the chosen database, including HUMAnN prescreen"
            )
    if PROFILE_TOOLS["metaphlan"]:
        CTX.targets.extend(
            expand(CTX.result("microbial_profiles", "metaphlan", "{sample}.tsv"), sample=CTX.samples)
        )

        rule microbial_metaphlan:
            input:
                r1=lambda wc: PROFILE_READS[wc.sample][0],
                r2=lambda wc: PROFILE_READS[wc.sample][1],
            output:
                profile=CTX.result("microbial_profiles", "metaphlan", "{sample}.tsv"),
                status=CTX.result("microbial_profiles", "metaphlan", "{sample}.status.json"),
            log:
                CTX.log("microbial_profiles", "{sample}", "metaphlan.log"),
            benchmark:
                CTX.log("microbial_profiles", "{sample}", "metaphlan.benchmark.tsv")
            conda:
                CTX.env("metaphlan")
            threads: 8
            resources:
                mem_mb=32000,
                runtime=720,
                sample_slots=1,
            params:
                script=EXT_SCRIPT,
                database=METAPHLAN_DATABASE,
                index=METAPHLAN_INDEX,
            shell:
                "python {params.script:q} metaphlan --reads {input.r1:q} {input.r2:q} --database {params.database:q} --index {params.index:q} --sample {wildcards.sample:q} --threads {threads} --out {output.profile:q} --status {output.status:q} > {log:q} 2>&1"

        rule microbial_metaphlan_merge:
            input:
                profiles=expand(
                    CTX.result("microbial_profiles", "metaphlan", "{sample}.tsv"), sample=CTX.samples
                ),
                statuses=expand(
                    CTX.result("microbial_profiles", "metaphlan", "{sample}.status.json"), sample=CTX.samples
                ),
            output:
                CTX.result("microbial_profiles", "metaphlan", "summary", "merged_abundance_table.tsv"),
            log:
                CTX.log("microbial_profiles", "shared", "metaphlan_merge.log"),
            benchmark:
                CTX.log("microbial_profiles", "shared", "metaphlan_merge.benchmark.tsv")
            conda:
                CTX.env("metaphlan")
            resources:
                mem_mb=16000,
                runtime=60,
                sample_slots=1,
            params:
                script=str(CTX.repo / "modules/microbial_profiles/scripts/profile_merge.py"),
                samples=CTX.samples,
            shell:
                "python {params.script:q} metaphlan --samples {params.samples:q} --profiles {input.profiles:q} --statuses {input.statuses:q} --output {output:q} > {log:q} 2>&1"

    if PROFILE_TOOLS["humann"]:
        HUMANN_NUCLEOTIDE = CTX.db("humann_nucleotide")
        HUMANN_PROTEIN = CTX.db("humann_protein")
        CTX.targets.extend(
            expand(
                CTX.result("microbial_profiles", "humann", "{sample}", "{sample}_pathabundance.tsv"),
                sample=CTX.samples,
            )
        )

        rule microbial_humann:
            input:
                r1=lambda wc: PROFILE_READS[wc.sample][0],
                r2=lambda wc: PROFILE_READS[wc.sample][1],
            output:
                genes=CTX.result("microbial_profiles", "humann", "{sample}", "{sample}_genefamilies.tsv"),
                abundance=CTX.result("microbial_profiles", "humann", "{sample}", "{sample}_pathabundance.tsv"),
                coverage=CTX.result("microbial_profiles", "humann", "{sample}", "{sample}_pathcoverage.tsv"),
                status=CTX.result("microbial_profiles", "humann", "{sample}", "status.json"),
            log:
                CTX.log("microbial_profiles", "{sample}", "humann.log"),
            benchmark:
                CTX.log("microbial_profiles", "{sample}", "humann.benchmark.tsv")
            conda:
                CTX.env("humann")
            threads: 8
            resources:
                mem_mb=32000,
                runtime=1440,
                sample_slots=1,
            params:
                script=EXT_SCRIPT,
                database=METAPHLAN_DATABASE,
                index=METAPHLAN_INDEX,
                nucleotide=HUMANN_NUCLEOTIDE,
                protein=HUMANN_PROTEIN,
                out=lambda wc: CTX.result("microbial_profiles", "humann", wc.sample),
            shell:
                "python {params.script:q} humann --reads {input.r1:q} {input.r2:q} --database {params.database:q} --index {params.index:q} --nucleotide {params.nucleotide:q} --protein {params.protein:q} --sample {wildcards.sample:q} --threads {threads} --out {params.out:q} --status {output.status:q} > {log:q} 2>&1"

        rule microbial_humann_merge:
            input:
                statuses=expand(
                    CTX.result("microbial_profiles", "humann", "{sample}", "status.json"), sample=CTX.samples
                ),
                genes=expand(
                    CTX.result("microbial_profiles", "humann", "{sample}", "{sample}_genefamilies.tsv"),
                    sample=CTX.samples,
                ),
                abundance=expand(
                    CTX.result("microbial_profiles", "humann", "{sample}", "{sample}_pathabundance.tsv"),
                    sample=CTX.samples,
                ),
                coverage=expand(
                    CTX.result("microbial_profiles", "humann", "{sample}", "{sample}_pathcoverage.tsv"),
                    sample=CTX.samples,
                ),
            output:
                genes=CTX.result("microbial_profiles", "humann", "genefamilies_joined.tsv"),
                abundance=CTX.result("microbial_profiles", "humann", "pathabundance_joined.tsv"),
                coverage=CTX.result("microbial_profiles", "humann", "pathcoverage_joined.tsv"),
                structure=CTX.result("microbial_profiles", "humann", "table_structure.tsv"),
            log:
                CTX.log("microbial_profiles", "shared", "humann_merge.log"),
            benchmark:
                CTX.log("microbial_profiles", "shared", "humann_merge.benchmark.tsv")
            conda:
                CTX.env("humann")
            resources:
                mem_mb=32000,
                runtime=120,
                sample_slots=1,
            params:
                script=str(CTX.repo / "modules/microbial_profiles/scripts/profile_merge.py"),
                samples=CTX.samples,
                out=CTX.result("microbial_profiles", "humann"),
            shell:
                "python {params.script:q} humann --samples {params.samples:q} --statuses {input.statuses:q} --genes {input.genes:q} --abundance {input.abundance:q} --coverage {input.coverage:q} --outdir {params.out:q} > {log:q} 2>&1"

    CTX.targets.extend(
        selected_outputs(
            {
                "microbial_kraken2_summary": PROFILE_TOOLS["kraken2"],
                "publish_microbial_taxonomy_receipt": PROFILE_TOOLS["kraken2"],
                "microbial_metaphlan_merge": PROFILE_TOOLS["metaphlan"],
                "microbial_humann_merge": PROFILE_TOOLS["humann"],
            }
        )
    )
