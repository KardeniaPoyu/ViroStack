"""Independent MAG construction, quality, catalog, abundance and annotation."""

import json
from pathlib import Path

if CTX.enabled("mag_annotation"):

    rule mag_genes:
        input:
            config=MAG_CONFIG,
            genomes=MAG_REPRESENTATIVES,
            quality=MAG_QUALITY,
        output:
            proteins=CTX.work("mag", "orfs", "proteins.faa"),
            mapping=CTX.work("mag", "orfs", "protein_to_mag.tsv"),
            status=CTX.work("mag", "orfs", "orf_status.tsv"),
            mags=CTX.work("mag", "orfs", "orf_mag_set.tsv"),
        log:
            CTX.log("mag_annotation", "shared", "prodigal.log"),
        benchmark:
            CTX.log("mag_annotation", "shared", "prodigal.benchmark.tsv")
        conda:
            CTX.env("prodigal")
        params:
            script=MAG_SCRIPT,
            root=MAG_ROOT,
            out=CTX.work("mag", "orfs"),
        shell:
            "python {params.script:q} orfs --config {input.config:q} --root {params.root:q} --out {params.out:q} --expected {output:q} > {log:q} 2>&1"

    rule mag_gene_delivery:
        input:
            proteins=rules.mag_genes.output.proteins,
            mapping=rules.mag_genes.output.mapping,
            status=rules.mag_genes.output.status,
        output:
            proteins=CTX.result("mag_annotation", "proteins.faa"),
            mapping=CTX.result("mag_annotation", "protein_to_mag.tsv"),
            status=CTX.result("mag_annotation", "orf_status.tsv"),
        log:
            CTX.log("mag_annotation", "shared", "gene-delivery.log"),
        benchmark:
            CTX.log("mag_annotation", "shared", "gene-delivery.benchmark.tsv")
        conda:
            CTX.env("core-python")
        shell:
            "cp {input.proteins:q} {output.proteins:q}; cp {input.mapping:q} {output.mapping:q}; cp {input.status:q} {output.status:q}; echo completed > {log:q}"

    CTX.targets.extend(list(rules.mag_gene_delivery.output))
    if MAG_ANNOTATION_TOOLS["eggnog"]:

        rule mag_eggnog:
            input:
                config=MAG_CONFIG,
                proteins=rules.mag_genes.output.proteins,
            output:
                CTX.result("mag_annotation", "eggnog", "mag.emapper.annotations"),
            log:
                CTX.log("mag_annotation", "shared", "eggnog.log"),
            benchmark:
                CTX.log("mag_annotation", "shared", "eggnog.benchmark.tsv")
            conda:
                CTX.env("eggnog")
            threads: 8
            resources:
                mem_mb=32000,
                runtime=1440,
                sample_slots=1,
            params:
                script=MAG_SCRIPT,
                root=MAG_ROOT,
                out=CTX.result("mag_annotation", "eggnog"),
            shell:
                "python {params.script:q} eggnog --config {input.config:q} --root {params.root:q} --out {params.out:q} --threads {threads} --expected {output:q} > {log:q} 2>&1"

    CTX.targets.extend(selected_outputs({"mag_eggnog": MAG_ANNOTATION_TOOLS["eggnog"]}))
    if MAG_ANNOTATION_TOOLS["kofam"]:

        rule mag_kofam:
            input:
                config=MAG_CONFIG,
                proteins=rules.mag_genes.output.proteins,
            output:
                CTX.result("mag_annotation", "kofam", "kofam.tsv"),
            log:
                CTX.log("mag_annotation", "shared", "kofam.log"),
            benchmark:
                CTX.log("mag_annotation", "shared", "kofam.benchmark.tsv")
            conda:
                CTX.env("kofam")
            threads: 8
            resources:
                mem_mb=16000,
                runtime=720,
                sample_slots=1,
            params:
                script=MAG_SCRIPT,
                root=MAG_ROOT,
                out=CTX.result("mag_annotation", "kofam"),
            shell:
                "python {params.script:q} kofam --config {input.config:q} --root {params.root:q} --out {params.out:q} --threads {threads} --expected {output:q} > {log:q} 2>&1"

    CTX.targets.extend(selected_outputs({"mag_kofam": MAG_ANNOTATION_TOOLS["kofam"]}))
    if MAG_PANELS:

        rule mag_functional_panel:
            input:
                config=MAG_CONFIG,
                proteins=rules.mag_genes.output.proteins,
            output:
                CTX.result("mag_annotation", "panels", "{panel}", "hits.tsv"),
            log:
                CTX.log("mag_annotation", "shared", "{panel}.log"),
            benchmark:
                CTX.log("mag_annotation", "shared", "{panel}.benchmark.tsv")
            wildcard_constraints:
                panel="|".join(MAG_PANELS),
            conda:
                CTX.env("diamond")
            threads: 8
            resources:
                mem_mb=16000,
                runtime=720,
                sample_slots=1,
            params:
                script=MAG_SCRIPT,
                root=MAG_ROOT,
                out=lambda wc: CTX.result("mag_annotation", "panels", wc.panel),
            shell:
                "python {params.script:q} panel --config {input.config:q} --root {params.root:q} --out {params.out:q} --threads {threads} --key {wildcards.panel:q} --expected {output:q} > {log:q} 2>&1"

        CTX.targets.extend(
            expand(CTX.result("mag_annotation", "panels", "{panel}", "hits.tsv"), panel=MAG_PANELS)
        )


if CTX.enabled("mag_annotation"):
    _mag_function_sources = {
        "panels": {x: CTX.result("mag_annotation", "panels", x, "hits.tsv") for x in MAG_PANELS}
    }
    if MAG_ANNOTATION_TOOLS["eggnog"]:
        _mag_function_sources["eggnog"] = CTX.result("mag_annotation", "eggnog", "mag.emapper.annotations")
    if MAG_ANNOTATION_TOOLS["kofam"]:
        _mag_function_sources["kofam"] = CTX.result("mag_annotation", "kofam", "kofam.tsv")
    _mag_function_inputs = list(_mag_function_sources["panels"].values()) + [
        _mag_function_sources[k] for k in ("eggnog", "kofam") if k in _mag_function_sources
    ]

    # The function tables state the MAG set they cover (orf_mag_set.tsv: the representatives
    # whose proteins were predicted) and take proportions over it (audit V11).
    rule mag_function_long:
        input:
            mapping=rules.mag_genes.output.mapping,
            status=rules.mag_genes.output.status,
            mags=rules.mag_genes.output.mags,
            annotations=_mag_function_inputs,
        output:
            table=CTX.result("mag_annotation", "mag_function.tsv"),
            status=CTX.result("mag_annotation", "mag_function_status.tsv"),
            summary=CTX.result("mag_annotation", "mag_function_summary.tsv"),
            provenance=CTX.result("mag_annotation", "mag_function.provenance.json"),
        log:
            CTX.log("mag_annotation", "shared", "function-long.log"),
        benchmark:
            CTX.log("mag_annotation", "shared", "function-long.benchmark.tsv")
        conda:
            CTX.env("core-python")
        params:
            script=CTX.script("integration/mag_deliver.py"),
            inputs=json.dumps(
                {
                    "mapping": CTX.work("mag", "orfs", "protein_to_mag.tsv"),
                    "mag_set": CTX.work("mag", "orfs", "orf_mag_set.tsv"),
                    "orf_status": CTX.work("mag", "orfs", "orf_status.tsv"),
                    "sources": _mag_function_sources,
                }
            ),
        shell:
            "python {params.script:q} functions --inputs {params.inputs:q} --output {output.table:q} --status-output {output.status:q} --summary-output {output.summary:q} --provenance {output.provenance:q} > {log:q} 2>&1"

    CTX.targets.extend(list(rules.mag_function_long.output))

    rule publish_mag_annotation_features:
        input:
            mags=rules.mag_genes.output.mags,
            table=rules.mag_function_long.output.table,
            status=rules.mag_function_long.output.status,
        output:
            table=ensure(CTX.result("mag_annotation", "mag_features.tsv"), non_empty=True),
            status=ensure(CTX.result("mag_annotation", "mag_features.status.json"), non_empty=True),
        log:
            CTX.log("mag_annotation", "shared", "mag_features.log"),
        benchmark:
            CTX.log("mag_annotation", "shared", "mag_features.benchmark.tsv")
        conda:
            CTX.env("core-python")
        params:
            script=str(CTX.repo / "modules/mag_annotation/scripts/publish_mag_features.py"),
        shell:
            "python {params.script:q} --mag-set {input.mags:q} --function {input.table:q} "
            "--function-status {input.status:q} --table {output.table:q} --status {output.status:q} > {log:q} 2>&1"

    CTX.targets.extend(list(rules.publish_mag_annotation_features.output))
