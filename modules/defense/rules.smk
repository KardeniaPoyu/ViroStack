"""Optional computational extensions, each independently selected by configuration."""

from pathlib import Path
import csv
import json
import re

EXT_SCRIPT = CTX.script("extensions/operations.py")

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
        benchmark:
            CTX.log("defense", "shared", "defensefinder.benchmark.tsv")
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
