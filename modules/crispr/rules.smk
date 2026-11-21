"""Optional computational extensions, each independently selected by configuration."""

from pathlib import Path
import csv
import json
import re

EXT_SCRIPT = CTX.script("extensions/operations.py")

if CTX.enabled("crispr"):
    CRISPR_SETTINGS = CTX.module("crispr")
    CRISPR_CONTIGS = {s: CTX.contigs(s) for s in CTX.samples}
    if not CRISPR_CONTIGS:
        raise ValueError("crispr requires samples with assemblies")

    CRISPR_IMPORT_MANIFEST, CRISPR_IMPORTED = CTX.crispr_array_imports()
    if CRISPR_IMPORT_MANIFEST:

        rule crispr_import_arrays:
            input:
                contigs=lambda wc: CRISPR_CONTIGS[wc.sample],
                manifest=CRISPR_IMPORT_MANIFEST,
                spacers=lambda wc: CRISPR_IMPORTED[wc.sample]["spacers"],
                arrays=lambda wc: CRISPR_IMPORTED[wc.sample]["arrays"],
            output:
                spacers=CTX.result("crispr", "{sample}", "spacers.fna"),
                gff=CTX.result("crispr", "{sample}", "arrays.gff"),
                status=CTX.result("crispr", "{sample}", "status.json"),
            log:
                CTX.log("crispr", "{sample}", "import_arrays.log"),
            benchmark:
                CTX.log("crispr", "{sample}", "import_arrays.benchmark.tsv")
            conda:
                CTX.env("core-python")
            params:
                script=str(CTX.repo / "modules/crispr/scripts/import_arrays.py"),
                out=lambda wc: CTX.result("crispr", wc.sample),
                repeats=CRISPR_SETTINGS["min_repeats"],
            shell:
                "python {params.script:q} --manifest {input.manifest:q} --assembly {input.contigs:q} "
                "--spacers {input.spacers:q} --arrays {input.arrays:q} --sample {wildcards.sample:q} "
                "--min-repeats {params.repeats} --output {params.out:q} > {log:q} 2>&1"

    else:

        rule crispr_arrays:
            input:
                contigs=lambda wc: CRISPR_CONTIGS[wc.sample],
            output:
                spacers=CTX.result("crispr", "{sample}", "spacers.fna"),
                gff=CTX.result("crispr", "{sample}", "arrays.gff"),
                status=CTX.result("crispr", "{sample}", "status.json"),
            log:
                CTX.log("crispr", "{sample}", "minced.log"),
            benchmark:
                CTX.log("crispr", "{sample}", "minced.benchmark.tsv")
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
            benchmark:
                CTX.log("crispr", "shared", "blast.benchmark.tsv")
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
