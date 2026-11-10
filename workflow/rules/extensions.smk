"""Optional computational extensions, each independently selected by configuration."""

from pathlib import Path
import csv
import json
import re

EXT_SCRIPT = CTX.script("extensions/operations.py")

if CTX.enabled("functional_annotation"):
    FUNCTION_SETTINGS = CTX.module("functional_annotation")
    FUNCTION_DIAMOND = FUNCTION_SETTINGS["diamond_databases"]
    FUNCTION_HMM = FUNCTION_SETTINGS["hmm_profiles"]
    FUNCTION_DIAMOND_EVIDENCE = FUNCTION_SETTINGS.get("diamond_evidence")
    FUNCTION_HMM_EVIDENCE = FUNCTION_SETTINGS.get("hmm_evidence")
    if FUNCTION_DIAMOND_EVIDENCE is None:
        FUNCTION_DIAMOND_EVIDENCE = {}
    if FUNCTION_HMM_EVIDENCE is None:
        FUNCTION_HMM_EVIDENCE = {}
    for selected, mapping in (
        (FUNCTION_DIAMOND, FUNCTION_DIAMOND_EVIDENCE),
        (FUNCTION_HMM, FUNCTION_HMM_EVIDENCE),
    ):
        if (
            not isinstance(mapping, dict)
            or set(mapping) - set(selected)
            or any(not isinstance(v, str) for v in mapping.values())
        ):
            raise ValueError("Functional evidence labels must map selected database IDs to strings")
    if any(not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", name) for name in FUNCTION_DIAMOND + FUNCTION_HMM):
        raise ValueError("Functional database IDs must be safe identifiers")
    if len(set(FUNCTION_DIAMOND + FUNCTION_HMM)) != len(FUNCTION_DIAMOND + FUNCTION_HMM):
        raise ValueError("Functional database IDs must be unique across search types")
    FUNCTION_DATABASES = {name: CTX.db(name) for name in FUNCTION_DIAMOND + FUNCTION_HMM}
    # Files handed to functional_delivery; the order is the record order of files.json.
    FUNCTION_DIAMOND_FILES = [
        *expand(CTX.result("functional_annotation", "diamond", "{database}.tsv"), database=FUNCTION_DIAMOND),
        *expand(
            CTX.result("functional_annotation", "diamond", "{database}.status.tsv"), database=FUNCTION_DIAMOND
        ),
    ]
    FUNCTION_HMM_FILES = [
        *expand(CTX.result("functional_annotation", "hmm", "{database}.tbl"), database=FUNCTION_HMM),
        *expand(CTX.result("functional_annotation", "hmm", "{database}.status.tsv"), database=FUNCTION_HMM),
        *expand(
            CTX.result("functional_annotation", "hmm", "summary", "{database}.tsv"), database=FUNCTION_HMM
        ),
    ]
    if FUNCTION_DIAMOND:

        rule functional_diamond:
            input:
                proteins=lambda wc: CTX.proteins(),
            output:
                hits=CTX.result("functional_annotation", "diamond", "{database}.tsv"),
                status=CTX.result("functional_annotation", "diamond", "{database}.status.tsv"),
            log:
                CTX.log("functional_annotation", "shared", "{database}.log"),
            wildcard_constraints:
                database="|".join(FUNCTION_DIAMOND),
            conda:
                CTX.env("diamond")
            threads: 8
            resources:
                mem_mb=16000,
                runtime=720,
                sample_slots=1,
            params:
                script=CTX.script("extensions/run_diamond_panel.py"),
                database=lambda wc: FUNCTION_DATABASES[wc.database],
                evalue=FUNCTION_SETTINGS["evalue"],
                identity=FUNCTION_SETTINGS["min_identity"],
                query_cover=FUNCTION_SETTINGS["query_coverage"],
                subject_cover=FUNCTION_SETTINGS["subject_coverage"],
            shell:
                "python {params.script:q} --query {input.proteins:q} --database {params.database:q} --output {output.hits:q} --status {output.status:q} --database-id {wildcards.database:q} --threads {threads} --evalue {params.evalue} --min-id {params.identity} --query-cover {params.query_cover} --subject-cover {params.subject_cover} > {log:q} 2>&1"

        rule functional_diamond_summary:
            input:
                hits=expand(
                    CTX.result("functional_annotation", "diamond", "{database}.tsv"),
                    database=FUNCTION_DIAMOND,
                ),
                statuses=expand(
                    CTX.result("functional_annotation", "diamond", "{database}.status.tsv"),
                    database=FUNCTION_DIAMOND,
                ),
            output:
                detail=CTX.result("functional_annotation", "summary", "functional_hits_detail.tsv"),
                summary=CTX.result("functional_annotation", "summary", "functional_database_summary.tsv"),
                manifest=CTX.result("functional_annotation", "summary", "functional_panel_manifest.tsv"),
                index=CTX.result("functional_annotation", "summary", "functional_panel_index.tsv"),
            log:
                CTX.log("functional_annotation", "shared", "diamond_summary.log"),
            conda:
                CTX.env("core-python")
            resources:
                mem_mb=8000,
                runtime=60,
                sample_slots=1,
            params:
                script=CTX.script("functional_summary/summarize.py"),
                databases=FUNCTION_DIAMOND,
                evidence=json.dumps(FUNCTION_DIAMOND_EVIDENCE),
            shell:
                "python {params.script:q} diamond --databases {params.databases:q} --hits {input.hits:q} --statuses {input.statuses:q} --detail {output.detail:q} --summary {output.summary:q} --manifest {output.manifest:q} --index {output.index:q} --evidence {params.evidence:q} > {log:q} 2>&1"

    if FUNCTION_HMM:

        rule functional_hmm:
            input:
                proteins=lambda wc: CTX.proteins(),
            output:
                hits=CTX.result("functional_annotation", "hmm", "{database}.tbl"),
                status=CTX.result("functional_annotation", "hmm", "{database}.status.tsv"),
            log:
                CTX.log("functional_annotation", "shared", "{database}.log"),
            wildcard_constraints:
                database="|".join(FUNCTION_HMM),
            conda:
                CTX.env("hmmer")
            threads: 8
            resources:
                mem_mb=16000,
                runtime=720,
                sample_slots=1,
            params:
                script=CTX.script("extensions/run_hmm_profile.py"),
                database=lambda wc: FUNCTION_DATABASES[wc.database],
            shell:
                "python {params.script:q} --query {input.proteins:q} --profile {params.database:q} --tblout {output.hits:q} --status {output.status:q} --label {wildcards.database:q} --threads {threads} > {log:q} 2>&1"

        rule functional_hmm_summary:
            input:
                hits=rules.functional_hmm.output.hits,
                status=rules.functional_hmm.output.status,
            output:
                CTX.result("functional_annotation", "hmm", "summary", "{database}.tsv"),
            log:
                CTX.log("functional_annotation", "shared", "{database}.hmm_summary.log"),
            wildcard_constraints:
                database="|".join(FUNCTION_HMM),
            conda:
                CTX.env("core-python")
            params:
                script=CTX.script("functional_summary/summarize.py"),
            shell:
                "python {params.script:q} hmm --label {wildcards.database:q} --hits {input.hits:q} --status {input.status:q} --output {output:q} > {log:q} 2>&1"

        rule functional_hmm_manifest:
            input:
                summaries=expand(
                    CTX.result("functional_annotation", "hmm", "summary", "{database}.tsv"),
                    database=FUNCTION_HMM,
                ),
                statuses=expand(
                    CTX.result("functional_annotation", "hmm", "{database}.status.tsv"),
                    database=FUNCTION_HMM,
                ),
            output:
                CTX.result("functional_annotation", "hmm", "profile_panel_manifest.tsv"),
            log:
                CTX.log("functional_annotation", "shared", "profile_manifest.log"),
            conda:
                CTX.env("core-python")
            params:
                script=CTX.script("functional_summary/summarize.py"),
                labels=FUNCTION_HMM,
                evidence=json.dumps(FUNCTION_HMM_EVIDENCE),
            shell:
                "python {params.script:q} hmm-manifest --labels {params.labels:q} --summaries {input.summaries:q} --statuses {input.statuses:q} --output {output:q} --evidence {params.evidence:q} > {log:q} 2>&1"

    if FUNCTION_SETTINGS["amrfinder"]:
        AMR_DATABASE = CTX.db("amrfinderplus")

        rule functional_amrfinder:
            input:
                proteins=lambda wc: CTX.proteins(),
            output:
                CTX.result("functional_annotation", "amrfinderplus", "hits.tsv"),
            log:
                CTX.log("functional_annotation", "shared", "amrfinderplus.log"),
            conda:
                CTX.env("amrfinderplus")
            threads: 8
            resources:
                mem_mb=16000,
                runtime=720,
                sample_slots=1,
            params:
                database=AMR_DATABASE,
            shell:
                "amrfinder -p {input.proteins:q} -d {params.database:q} --threads {threads} --plus -o {output:q} > {log:q} 2>&1"

        rule functional_amrfinder_summary:
            input:
                rules.functional_amrfinder.output,
            output:
                CTX.result("functional_annotation", "amrfinderplus", "summary.tsv"),
            log:
                CTX.log("functional_annotation", "shared", "amrfinder_summary.log"),
            conda:
                CTX.env("core-python")
            params:
                script=CTX.script("functional_summary/summarize.py"),
            shell:
                "python {params.script:q} amr --hits {input:q} --output {output:q} > {log:q} 2>&1"

    if FUNCTION_SETTINGS["resfinder"]:
        RESFINDER_DIRECTORY = Path(CTX.db("resfinder")).resolve()
        RESFINDER_PREFIX = Path(FUNCTION_SETTINGS["resfinder_index_prefix"])
        if RESFINDER_PREFIX.is_absolute() or ".." in RESFINDER_PREFIX.parts:
            raise ValueError(
                "functional_annotation.resfinder_index_prefix must stay inside its database directory"
            )
        RESFINDER_DATABASE = str((RESFINDER_DIRECTORY / RESFINDER_PREFIX).resolve())
        if RESFINDER_DIRECTORY not in Path(RESFINDER_DATABASE).parents:
            raise ValueError("ResFinder index resolves outside its database directory")

        rule functional_resfinder:
            input:
                catalog=lambda wc: CTX.catalog(),
            output:
                CTX.result("functional_annotation", "resfinder", "hits.tsv"),
            log:
                CTX.log("functional_annotation", "shared", "resfinder.log"),
            conda:
                CTX.env("blast")
            threads: 8
            resources:
                mem_mb=16000,
                runtime=720,
                sample_slots=1,
            params:
                database=RESFINDER_DATABASE,
            shell:
                'test -s {params.database:q}.nhr; test -s {params.database:q}.nin; test -s {params.database:q}.nsq; blastn -query {input.catalog:q} -db {params.database:q} -out {output:q} -outfmt "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qcovs" -evalue 1e-5 -num_threads {threads} > {log:q} 2>&1'

    FUNCTION_RESULTS = [
        *FUNCTION_DIAMOND_FILES,
        *selected_outputs({"functional_diamond_summary": bool(FUNCTION_DIAMOND)}),
        *FUNCTION_HMM_FILES,
        *selected_outputs(
            {
                "functional_hmm_manifest": bool(FUNCTION_HMM),
                "functional_amrfinder": FUNCTION_SETTINGS["amrfinder"],
                "functional_amrfinder_summary": FUNCTION_SETTINGS["amrfinder"],
                "functional_resfinder": FUNCTION_SETTINGS["resfinder"],
            }
        ),
    ]
    if not FUNCTION_RESULTS:
        raise ValueError("functional_annotation enabled without any selected database or tool")

    rule functional_delivery:
        input:
            FUNCTION_RESULTS,
        output:
            CTX.result("functional_annotation", "files.json"),
        log:
            CTX.log("functional_annotation", "shared", "delivery.log"),
        conda:
            CTX.env("core-python")
        params:
            script=EXT_SCRIPT,
        shell:
            "python {params.script:q} manifest --inputs {input:q} --out {output:q} > {log:q} 2>&1"

    CTX.targets.extend(list(rules.functional_delivery.output))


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
            log:
                CTX.log("microbial_profiles", "shared", "kraken2_summary.log"),
            conda:
                CTX.env("core-python")
            resources:
                mem_mb=16000,
                runtime=60,
                sample_slots=1,
            params:
                script=CTX.script("microbial/kraken_summary.py"),
                samples=CTX.samples,
                rank=KRAKEN_RANK,
            shell:
                "python {params.script:q} --samples {params.samples:q} --reports {input.reports:q} --rank {params.rank:q} --merged {output.merged:q} --taxonomy {output.taxonomy:q} > {log:q} 2>&1"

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
            conda:
                CTX.env("metaphlan")
            resources:
                mem_mb=16000,
                runtime=60,
                sample_slots=1,
            params:
                script=CTX.script("microbial/profile_merge.py"),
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
            log:
                CTX.log("microbial_profiles", "shared", "humann_merge.log"),
            conda:
                CTX.env("humann")
            resources:
                mem_mb=32000,
                runtime=120,
                sample_slots=1,
            params:
                script=CTX.script("microbial/profile_merge.py"),
                samples=CTX.samples,
                out=CTX.result("microbial_profiles", "humann"),
            shell:
                "python {params.script:q} humann --samples {params.samples:q} --statuses {input.statuses:q} --genes {input.genes:q} --abundance {input.abundance:q} --coverage {input.coverage:q} --outdir {params.out:q} > {log:q} 2>&1"

    CTX.targets.extend(
        selected_outputs(
            {
                "microbial_kraken2_summary": PROFILE_TOOLS["kraken2"],
                "microbial_metaphlan_merge": PROFILE_TOOLS["metaphlan"],
                "microbial_humann_merge": PROFILE_TOOLS["humann"],
            }
        )
    )


if CTX.enabled("crispr"):
    CRISPR_SETTINGS = CTX.module("crispr")
    CRISPR_CONTIGS = {s: CTX.contigs(s) for s in CTX.samples}
    if not CRISPR_CONTIGS:
        raise ValueError("crispr requires samples with assemblies")

    rule crispr_arrays:
        input:
            contigs=lambda wc: CRISPR_CONTIGS[wc.sample],
        output:
            spacers=CTX.result("crispr", "{sample}", "spacers.fna"),
            gff=CTX.result("crispr", "{sample}", "arrays.gff"),
            status=CTX.result("crispr", "{sample}", "status.json"),
        log:
            CTX.log("crispr", "{sample}", "minced.log"),
        conda:
            CTX.env("minced")
        resources:
            mem_mb=8000,
            runtime=240,
            sample_slots=1,
        params:
            script=EXT_SCRIPT,
            out=lambda wc: CTX.result("crispr", wc.sample),
            repeats=CRISPR_SETTINGS["min_repeats"],
        shell:
            "python {params.script:q} minced --input {input.contigs:q} --out {params.out:q} --sample {wildcards.sample:q} --min-repeats {params.repeats} > {log:q} 2>&1"

    CTX.targets.extend(expand(CTX.result("crispr", "{sample}", "status.json"), sample=CTX.samples))
    if CRISPR_SETTINGS["match_viruses"]:
        CRISPR_CATALOG = CTX.catalog()

        rule crispr_viral_matches:
            input:
                spacers=expand(CTX.result("crispr", "{sample}", "spacers.fna"), sample=CTX.samples),
                catalog=CRISPR_CATALOG,
            output:
                hits=CTX.result("crispr", "shared", "hits.tsv"),
                status=CTX.result("crispr", "shared", "status.json"),
            log:
                CTX.log("crispr", "shared", "blast.log"),
            conda:
                CTX.env("blast")
            threads: 8
            resources:
                mem_mb=16000,
                runtime=720,
                sample_slots=1,
            params:
                script=EXT_SCRIPT,
                out=CTX.result("crispr", "shared"),
                identity=CRISPR_SETTINGS["min_identity"],
                mismatches=CRISPR_SETTINGS["max_mismatch"],
            shell:
                "python {params.script:q} spacer-match --inputs {input.spacers:q} --catalog {input.catalog:q} --out {params.out:q} --min-identity {params.identity} --max-mismatch {params.mismatches} --threads {threads} > {log:q} 2>&1"

    CTX.targets.extend(selected_outputs({"crispr_viral_matches": CRISPR_SETTINGS["match_viruses"]}))


if CTX.enabled("defense"):
    DEFENSE_SETTINGS = CTX.module("defense")
    DEFENSE_TARGET = DEFENSE_SETTINGS["target"]
    if DEFENSE_TARGET not in ("viruses", "mags"):
        raise ValueError("defense.target must be viruses or mags")
    if DEFENSE_TARGET == "viruses":
        DEFENSE_INPUT = CTX.proteins()
        DEFENSE_PROTEIN_INPUTS = []
    else:
        if not DEFENSE_SETTINGS.get("proteins_manifest"):
            raise ValueError("defense.proteins_manifest must explicitly map genome_id to proteins")
        DEFENSE_INPUT = CTX.data_path(DEFENSE_SETTINGS["proteins_manifest"])
        with open(DEFENSE_INPUT) as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            if not reader.fieldnames or not {"genome_id", "proteins"} <= set(reader.fieldnames):
                raise ValueError("Defense manifest requires genome_id and proteins columns")
            DEFENSE_MANIFEST_ROWS = list(reader)
        if not DEFENSE_MANIFEST_ROWS:
            raise ValueError("Defense manifest is empty")
        DEFENSE_PROTEIN_INPUTS = [CTX.data_path(row["proteins"]) for row in DEFENSE_MANIFEST_ROWS]
    DEFENSE_MODELS = CTX.db("defensefinder")

    rule defense_systems:
        input:
            manifest=DEFENSE_INPUT,
            proteins=DEFENSE_PROTEIN_INPUTS,
        output:
            CTX.result("defense", "tables.json"),
        log:
            CTX.log("defense", "shared", "defensefinder.log"),
        conda:
            CTX.env("defensefinder")
        threads: 8
        resources:
            mem_mb=16000,
            runtime=1440,
            sample_slots=1,
        params:
            script=EXT_SCRIPT,
            out=CTX.result("defense"),
            target=DEFENSE_TARGET,
            project=str(CTX.project),
            models=DEFENSE_MODELS,
            anti="--antidefense" if DEFENSE_SETTINGS["antidefense"] else "",
        shell:
            "python {params.script:q} defense --input {input.manifest:q} --out {params.out:q} --target {params.target:q} --project {params.project:q} --database {params.models:q} --threads {threads} {params.anti} > {log:q} 2>&1"

    CTX.targets.extend(list(rules.defense_systems.output))


if CTX.enabled("microdiversity"):
    MICRO_SETTINGS = CTX.module("microdiversity")
    MICRO_CATALOG = CTX.catalog()
    MICRO_READS = {s: CTX.reads(s) for s in CTX.samples}
    if not MICRO_READS:
        raise ValueError("microdiversity requires paired reads and a viral catalog")
    MICRO_INDEX = CTX.work("microdiversity", "index", "catalog")

    rule microdiversity_index:
        input:
            MICRO_CATALOG,
        output:
            directory(CTX.work("microdiversity", "index")),
        log:
            CTX.log("microdiversity", "shared", "index.log"),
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
            catalog=MICRO_CATALOG,
        output:
            CTX.result("microdiversity", "{sample}", "profile", "output", "profile_scaffold_info.tsv"),
        log:
            CTX.log("microdiversity", "{sample}", "instrain.log"),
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
                extra=f"--scaffolds {shlex.quote(MICRO_COMPARE_SCAFFOLDS)}" if MICRO_COMPARE_SCAFFOLDS else "",
            shell:
                "inStrain compare -i {params.profiles:q} -o {params.out:q} -p {threads} {params.extra} > {log:q} 2>&1"

        CTX.targets.extend(list(rules.microdiversity_compare.output))
