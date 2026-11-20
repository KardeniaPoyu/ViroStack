"""Evidence integration from explicitly bound or enabled upstream products."""

import json

if CTX.enabled("functional_summary"):
    _functional_validation = {}
    _functional_marker = CTX.work("functional_summary", "validated", "{branch}.json")
    FS_SETTINGS = CTX.module("functional_summary")
    if not FS_SETTINGS["mge"]["enabled"] and not FS_SETTINGS["kegg"]["enabled"]:
        raise ValueError("functional_summary requires mge or kegg")
    if FS_SETTINGS["mge"]["enabled"]:
        MGE_GENE = CTX.functional_gene_inputs("mge_annotations")
        MGE_ANNOTATIONS = MGE_GENE["artifact"] if MGE_GENE else CTX.evidence_annotations(FS_SETTINGS["mge"])
        MGE_SET = None if FS_SETTINGS["mge"].get("abundance") else CTX.functional_abundance_inputs()
        MGE_ABUNDANCE = MGE_SET["tpm"] if MGE_SET else CTX.evidence_abundance(FS_SETTINGS["mge"])
        MGE_VALIDATION = []
        if MGE_GENE or MGE_SET:
            _functional_validation["mge"] = {"gene": MGE_GENE, "abundance": MGE_SET}
            MGE_VALIDATION = [CTX.work("functional_summary", "validated", "mge.json")]

        rule evidence_mge:
            input:
                annotations=MGE_ANNOTATIONS,
                abundance=MGE_ABUNDANCE,
                validation=MGE_VALIDATION,
            output:
                genes=CTX.result("functional_summary", "mge", "mge_gene_evidence.tsv"),
                votu=CTX.result("functional_summary", "mge", "mge_votu_summary.tsv"),
                carrier=CTX.result("functional_summary", "mge", "mge_carrier_abundance.tsv"),
                manifest=CTX.result("functional_summary", "mge", "mge_evidence_manifest.tsv"),
            log:
                CTX.log("functional_summary", "shared", "mge.log"),
            benchmark:
                CTX.log("functional_summary", "shared", "mge.benchmark.tsv")
            conda:
                CTX.env("core-python")
            resources:
                mem_mb=8000,
                runtime=60,
                sample_slots=1,
            params:
                script=str(CTX.repo / "modules/functional_summary/scripts/build_mge_evidence.py"),
                out=CTX.result("functional_summary", "mge"),
            shell:
                "python {params.script:q} --annotation {input.annotations:q} --abundance {input.abundance:q} --outdir {params.out:q} > {log:q} 2>&1"

    CTX.targets.extend(selected_outputs({"evidence_mge": FS_SETTINGS["mge"]["enabled"]}))
    if FS_SETTINGS["kegg"]["enabled"]:
        KEGG_SETTINGS = FS_SETTINGS["kegg"]
        KEGG_CARRIERS = KEGG_SETTINGS["likely_bacterial_carriers"]
        if KEGG_CARRIERS not in ("keep", "exclude"):
            raise ValueError("functional_summary.kegg.likely_bacterial_carriers must be keep or exclude")
        KEGG_GENE = None if KEGG_SETTINGS.get("master") else CTX.functional_gene_inputs("kegg_master")
        if KEGG_SETTINGS.get("master"):
            KEGG_MASTER = CTX.data_path(KEGG_SETTINGS["master"])
        elif KEGG_GENE:
            KEGG_MASTER = KEGG_GENE["artifact"]
        elif CTX.enabled("result_summary"):
            KEGG_MASTER = CTX.result("result_summary", "annotation.tsv")
            _kegg_flags = (
                CTX.enabled("contamination_flags")
                or CTX.module("result_summary")["imports"]["contamination_flags"]
            )
            if KEGG_CARRIERS == "exclude" and not _kegg_flags:
                raise ValueError(
                    "functional_summary.kegg.likely_bacterial_carriers: exclude needs contamination flags: "
                    "enable contamination_flags or set result_summary.imports.contamination_flags"
                )
        else:
            raise ValueError(
                "KEGG summary requires an explicit master annotation table or result_summary"
            )
        if bool(KEGG_SETTINGS.get("abundance")) != bool(KEGG_SETTINGS.get("metadata")):
            raise ValueError("KEGG abundance and metadata must be supplied together")
        KEGG_SET = None if KEGG_SETTINGS.get("abundance") else CTX.functional_abundance_inputs()
        KEGG_VALIDATION = []
        if KEGG_GENE or KEGG_SET:
            _functional_validation["kegg"] = {"gene": KEGG_GENE, "abundance": KEGG_SET}
            KEGG_VALIDATION = [CTX.work("functional_summary", "validated", "kegg.json")]
        if KEGG_SETTINGS.get("abundance"):
            KEGG_ABUNDANCE = CTX.data_path(KEGG_SETTINGS["abundance"])
            KEGG_METADATA = CTX.data_path(KEGG_SETTINGS["metadata"])
        elif KEGG_SET or CTX.enabled("viral_abundance"):
            KEGG_ABUNDANCE = CTX.work("functional_summary", "kegg", "abundance_long.tsv")
            KEGG_METADATA = CTX.work("functional_summary", "kegg", "sample_metadata.tsv")

            rule evidence_kegg_abundance_adapter:
                input:
                    tpm=KEGG_SET["tpm"] if KEGG_SET else CTX.viral_abundance("tpm"),
                    counts=KEGG_SET["counts"] if KEGG_SET else CTX.viral_abundance("counts"),
                    validation=KEGG_VALIDATION,
                    samples=CTX.config["samples"],
                output:
                    abundance=KEGG_ABUNDANCE,
                    metadata=KEGG_METADATA,
                log:
                    CTX.log("functional_summary", "shared", "kegg_input.log"),
                benchmark:
                    CTX.log("functional_summary", "shared", "kegg_input.benchmark.tsv")
                conda:
                    CTX.env("core-python")
                resources:
                    mem_mb=8000,
                    runtime=60,
                    sample_slots=1,
                params:
                    script=str(CTX.repo / "modules/functional_summary/scripts/abundance_adapter.py"),
                shell:
                    "python {params.script:q} --tpm {input.tpm:q} --counts {input.counts:q} --sample-table {input.samples:q} --abundance-out {output.abundance:q} --metadata-out {output.metadata:q} > {log:q} 2>&1"

        else:
            raise ValueError("KEGG summary requires viral abundance or explicit abundance and metadata")
        KEGG_DB = CTX.db("kegg_mapping")
        KEGG_FILES = [
            str(Path(KEGG_DB) / f"ko_to_{layer}.tsv") for layer in ("pathway", "module", "brite")
        ] + [str(Path(KEGG_DB) / f"{layer}_list.tsv") for layer in ("pathway", "module", "brite")]

        rule evidence_kegg:
            input:
                master=KEGG_MASTER,
                abundance=KEGG_ABUNDANCE,
                metadata=KEGG_METADATA,
                mapping=KEGG_FILES,
                validation=KEGG_VALIDATION,
            output:
                detail=CTX.result("functional_summary", "kegg", "kegg_ko_pathway_module_brite_detail.tsv"),
                pathway_tpm=CTX.result("functional_summary", "kegg", "kegg_pathway_tpm.tsv"),
                pathway_reads=CTX.result("functional_summary", "kegg", "kegg_pathway_mapped_reads.tsv"),
                module_tpm=CTX.result("functional_summary", "kegg", "kegg_module_tpm.tsv"),
                module_reads=CTX.result("functional_summary", "kegg", "kegg_module_mapped_reads.tsv"),
                brite_tpm=CTX.result("functional_summary", "kegg", "kegg_brite_tpm.tsv"),
                brite_reads=CTX.result("functional_summary", "kegg", "kegg_brite_mapped_reads.tsv"),
                layer_totals=CTX.result("functional_summary", "kegg", "kegg_layer_totals.tsv"),
                carriers=CTX.result("functional_summary", "kegg", "kegg_carrier_selection.tsv"),
                manifest=CTX.result("functional_summary", "kegg", "kegg_aggregation_manifest.json"),
            log:
                CTX.log("functional_summary", "shared", "kegg.log"),
            benchmark:
                CTX.log("functional_summary", "shared", "kegg.benchmark.tsv")
            conda:
                CTX.env("core-python")
            resources:
                mem_mb=8000,
                runtime=60,
                sample_slots=1,
            params:
                script=str(CTX.repo / "modules/amg_evidence/scripts/guarded_evidence.py"),
                helper=str(CTX.repo / "modules/functional_summary/scripts/aggregate_kegg_modules.py"),
                database=KEGG_DB,
                out=CTX.result("functional_summary", "kegg"),
                carriers=KEGG_CARRIERS,
            shell:
                "python {params.script:q} kegg --script {params.helper:q} --master {input.master:q} --abundance {input.abundance:q} --metadata {input.metadata:q} --kofam-dir {params.database:q} --outdir {params.out:q} --likely-bacterial-carriers {params.carriers} > {log:q} 2>&1"

    CTX.targets.extend(selected_outputs({"evidence_kegg": FS_SETTINGS["kegg"]["enabled"]}))
    if _functional_validation:

        rule functional_summary_validate_inputs:
            input:
                lambda wildcards: CTX.functional_validation_files(_functional_validation, wildcards.branch),
            output:
                _functional_marker,
            log:
                CTX.log("functional_summary", "shared", "validate_{branch}.log"),
            wildcard_constraints:
                branch="mge|kegg",
            conda:
                CTX.env("core-python")
            params:
                script=str(CTX.repo / "modules/functional_summary/scripts/input_checks.py"),
                binding=lambda wildcards: json.dumps(_functional_validation[wildcards.branch], sort_keys=True),
            shell:
                "python {params.script:q} --binding {params.binding:q} --output {output:q} > {log:q} 2>&1"
