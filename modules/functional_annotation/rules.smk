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
    # hmmsearch --cut_ga needs a GA line in every profile; CFG019 here when a present file lacks them.
    FUNCTION_HMM_GA = CTX.hmm_gathering_cutoff([FUNCTION_DATABASES[name] for name in FUNCTION_HMM])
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
            benchmark:
                CTX.log("functional_annotation", "shared", "{database}.benchmark.tsv")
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
                script=str(CTX.repo / "modules/functional_annotation/scripts/run_diamond_panel.py"),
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
            benchmark:
                CTX.log("functional_annotation", "shared", "diamond_summary.benchmark.tsv")
            conda:
                CTX.env("core-python")
            resources:
                mem_mb=8000,
                runtime=60,
                sample_slots=1,
            params:
                script=str(CTX.repo / "modules/functional_summary/scripts/summarize.py"),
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
            benchmark:
                CTX.log("functional_annotation", "shared", "{database}.benchmark.tsv")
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
                script=str(CTX.repo / "modules/functional_annotation/scripts/run_hmm_profile.py"),
                database=lambda wc: FUNCTION_DATABASES[wc.database],
            shell:
                # With the setting off the command is exactly the one earlier releases ran.
                "python {params.script:q} --query {input.proteins:q} --profile {params.database:q} --tblout {output.hits:q} --status {output.status:q} --label {wildcards.database:q} --threads {threads}"
                + (" --cut-ga" if FUNCTION_HMM_GA else "")
                + " > {log:q} 2>&1"

        rule functional_hmm_summary:
            input:
                hits=rules.functional_hmm.output.hits,
                status=rules.functional_hmm.output.status,
            output:
                CTX.result("functional_annotation", "hmm", "summary", "{database}.tsv"),
            log:
                CTX.log("functional_annotation", "shared", "{database}.hmm_summary.log"),
            benchmark:
                CTX.log("functional_annotation", "shared", "{database}.hmm_summary.benchmark.tsv")
            wildcard_constraints:
                database="|".join(FUNCTION_HMM),
            conda:
                CTX.env("core-python")
            params:
                script=str(CTX.repo / "modules/functional_summary/scripts/summarize.py"),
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
            benchmark:
                CTX.log("functional_annotation", "shared", "profile_manifest.benchmark.tsv")
            conda:
                CTX.env("core-python")
            params:
                script=str(CTX.repo / "modules/functional_summary/scripts/summarize.py"),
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
            benchmark:
                CTX.log("functional_annotation", "shared", "amrfinderplus.benchmark.tsv")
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
            benchmark:
                CTX.log("functional_annotation", "shared", "amrfinder_summary.benchmark.tsv")
            conda:
                CTX.env("core-python")
            params:
                script=str(CTX.repo / "modules/functional_summary/scripts/summarize.py"),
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
            benchmark:
                CTX.log("functional_annotation", "shared", "resfinder.benchmark.tsv")
            conda:
                CTX.env("blast")
            threads: 8
            resources:
                mem_mb=16000,
                runtime=720,
                sample_slots=1,
            params:
                database=RESFINDER_DATABASE,
                script=EXT_SCRIPT,
            shell:
                "python {params.script:q} resfinder --input {input.catalog:q} --database {params.database:q} --out {output:q} --threads {threads} > {log:q} 2>&1"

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
        benchmark:
            CTX.log("functional_annotation", "shared", "delivery.benchmark.tsv")
        conda:
            CTX.env("core-python")
        params:
            script=EXT_SCRIPT,
        shell:
            "python {params.script:q} manifest --inputs {input:q} --out {output:q} > {log:q} 2>&1"

    CTX.targets.extend(list(rules.functional_delivery.output))
