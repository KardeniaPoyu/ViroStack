"""Independent MAG construction, quality, catalog, abundance and annotation."""

import json
import shlex
from pathlib import Path

if CTX.enabled("mag_catalog"):
    if not CTX.enabled("mag_quality") and MAG_CATALOG_SOURCE != "collection":

        rule mag_import_selected:
            input:
                MAG_EXTERNAL_SELECTED,
            output:
                directory(MAG_SELECTED),
            log:
                CTX.log("mag_catalog", "shared", "import.log"),
            benchmark:
                CTX.log("mag_catalog", "shared", "import.benchmark.tsv")
            conda:
                CTX.env("core-python")
            params:
                script=MAG_SCRIPT,
            shell:
                "python {params.script:q} import --source {input:q} --out {output:q} > {log:q} 2>&1"

    rule mag_genome_info:
        input:
            genomes=MAG_SELECTED,
            quality=MAG_QUALITY,
        output:
            CTX.work("mag", "genomeInfo.csv"),
        log:
            CTX.log("mag_catalog", "shared", "genome-info.log"),
        benchmark:
            CTX.log("mag_catalog", "shared", "genome-info.benchmark.tsv")
        conda:
            CTX.env("core-python")
        params:
            script=MAG_SCRIPT,
        shell:
            "python {params.script:q} genome-info --source {input.genomes:q} --quality-table {input.quality:q} --out {output:q} > {log:q} 2>&1"

    rule mag_dereplicate:
        input:
            config=MAG_CONFIG,
            genomes=MAG_SELECTED,
            info=rules.mag_genome_info.output,
        output:
            genomes=directory(CTX.work("mag", "drep", "dereplicated_genomes")),
            mapping=CTX.work("mag", "drep", "candidate_to_representative.tsv"),
            status=CTX.work("mag", "drep", "status.json"),
        log:
            CTX.log("mag_catalog", "shared", "drep.log"),
        benchmark:
            CTX.log("mag_catalog", "shared", "drep.benchmark.tsv")
        conda:
            CTX.env("drep")
        threads: 8
        resources:
            mem_mb=64000,
            runtime=2880,
            sample_slots=1,
        params:
            script=MAG_SCRIPT,
            root=MAG_ROOT,
            out=CTX.work("mag", "drep"),
        shell:
            "python {params.script:q} drep --config {input.config:q} --root {params.root:q} --out {params.out:q} --threads {threads} --expected {output:q} > {log:q} 2>&1"

    rule mag_catalog_delivery:
        input:
            genomes=rules.mag_dereplicate.output.genomes,
            mapping=rules.mag_dereplicate.output.mapping,
        output:
            genomes=directory(MAG_REPRESENTATIVES),
            mapping=CTX.result("mag_catalog", "candidate_to_representative.tsv"),
        log:
            CTX.log("mag_catalog", "shared", "delivery.log"),
        benchmark:
            CTX.log("mag_catalog", "shared", "delivery.benchmark.tsv")
        conda:
            CTX.env("core-python")
        params:
            script=MAG_SCRIPT,
        shell:
            "python {params.script:q} publish --source {input.genomes:q} --out {output.genomes:q} --mapping {input.mapping:q} > {log:q} 2>&1"

    CTX.targets.extend(list(rules.mag_catalog_delivery.output))
    if MAG_COLLECTION_MODE == "candidates" and MAG_QUALITY_SOURCE == "collection":

        rule mag_candidate_promotion:
            input:
                sources=rules.mag_collect_candidates.output.mapping,
                contigs=rules.mag_collect_candidates.output.contigs,
                quality=rules.mag_select.output.quality,
                membership=rules.mag_dereplicate.output.mapping,
            output:
                mapping=CTX.result("mag_catalog", "candidate_to_representative_all.tsv"),
                contigs=CTX.result("mag_catalog", "candidate_contig_to_bin.tsv"),
                candidate_quality=CTX.result("mag_catalog", "candidate_quality.tsv"),
                representative_quality=CTX.result("mag_catalog", "mag_quality.tsv"),
                representative_contigs=CTX.result("mag_catalog", "contig_to_bin.tsv"),
                provenance=CTX.result("mag_catalog", "candidate_promotion.provenance.json"),
            log:
                CTX.log("mag_catalog", "shared", "candidate-promotion.log"),
            benchmark:
                CTX.log("mag_catalog", "shared", "candidate-promotion.benchmark.tsv")
            conda:
                CTX.env("core-python")
            params:
                script=CTX.script("mag/promotion.py"),
            shell:
                "python {params.script:q} --sources {input.sources:q} --contigs {input.contigs:q} --quality {input.quality:q} --membership {input.membership:q} --mapping-out {output.mapping:q} --contigs-out {output.contigs:q} --candidate-quality-out {output.candidate_quality:q} --representative-quality-out {output.representative_quality:q} --representative-contigs-out {output.representative_contigs:q} --provenance-out {output.provenance:q} > {log:q} 2>&1"

    CTX.targets.extend(
        selected_outputs(
            {
                "mag_candidate_promotion": MAG_COLLECTION_MODE == "candidates"
                and MAG_QUALITY_SOURCE == "collection"
            }
        )
    )
    # The promotion rule above writes this table in candidates mode; every other catalog gets the
    # same file (the quality table's rows for the representatives) so `export` can always copy it.
    MAG_PROMOTED = MAG_COLLECTION_MODE == "candidates" and MAG_QUALITY_SOURCE == "collection"
    if not MAG_PROMOTED:

        rule mag_representative_quality:
            input:
                genomes=rules.mag_catalog_delivery.output.genomes,
                quality=MAG_QUALITY,
            output:
                CTX.result("mag_catalog", "mag_quality.tsv"),
            log:
                CTX.log("mag_catalog", "shared", "representative-quality.log"),
            benchmark:
                CTX.log("mag_catalog", "shared", "representative-quality.benchmark.tsv")
            conda:
                CTX.env("core-python")
            params:
                script=MAG_SCRIPT,
            shell:
                "python {params.script:q} representative-quality --source {input.genomes:q} --quality-table {input.quality:q} --out {output:q} > {log:q} 2>&1"

    CTX.targets.extend(selected_outputs({"mag_representative_quality": not MAG_PROMOTED}))
    if CTX.module("mag_catalog")["taxonomy"]:

        rule mag_taxonomy:
            input:
                config=MAG_CONFIG,
                genomes=MAG_REPRESENTATIVES,
            output:
                CTX.result("mag_catalog", "taxonomy", "mag_taxonomy.tsv"),
            log:
                CTX.log("mag_catalog", "shared", "taxonomy.log"),
            benchmark:
                CTX.log("mag_catalog", "shared", "taxonomy.benchmark.tsv")
            conda:
                CTX.env("gtdbtk")
            threads: 8
            resources:
                mem_mb=64000,
                runtime=2880,
                sample_slots=1,
            params:
                script=MAG_SCRIPT,
                root=MAG_ROOT,
                out=CTX.result("mag_catalog", "taxonomy"),
            shell:
                "python {params.script:q} taxonomy --config {input.config:q} --root {params.root:q} --out {params.out:q} --threads {threads} --expected {output:q} > {log:q} 2>&1"

    CTX.targets.extend(selected_outputs({"mag_taxonomy": CTX.module("mag_catalog")["taxonomy"]}))
    _mag_set_inputs = {}
    if CTX.module("mag_catalog")["taxonomy"]:
        _mag_set_inputs["--taxonomy"] = CTX.result("mag_catalog", "taxonomy", "mag_taxonomy.tsv")
    if MAG_PROMOTED:
        _mag_set_inputs["--membership"] = CTX.result("mag_catalog", "contig_to_bin.tsv")

    rule publish_mag_catalog_set:
        input:
            genomes=MAG_REPRESENTATIVES,
            quality=CTX.result("mag_catalog", "mag_quality.tsv"),
            retained=list(_mag_set_inputs.values()),
        output:
            table=ensure(CTX.result("mag_catalog", "mag_set.tsv"), non_empty=True),
            status=ensure(CTX.result("mag_catalog", "mag_set.status.json"), non_empty=True),
        log:
            CTX.log("mag_catalog", "shared", "mag_set.log"),
        benchmark:
            CTX.log("mag_catalog", "shared", "mag_set.benchmark.tsv")
        conda:
            CTX.env("core-python")
        params:
            script=str(CTX.repo / "modules/mag_catalog/scripts/publish_mag_set.py"),
            retained=shlex.join([item for pair in _mag_set_inputs.items() for item in pair]),
        shell:
            "python {params.script:q} --genomes {input.genomes:q} --quality {input.quality:q} "
            "--table {output.table:q} --status {output.status:q} {params.retained} > {log:q} 2>&1"

    CTX.targets.extend(list(rules.publish_mag_catalog_set.output))
