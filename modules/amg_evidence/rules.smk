"""Evidence integration from explicitly bound or enabled upstream products."""

from control.retained_feature_inputs import bind_retained_feature

if CTX.enabled("amg_evidence"):
    AMG_SETTINGS = CTX.module("amg_evidence")
    AMG_ANNOTATIONS = CTX.evidence_annotations(AMG_SETTINGS)
    # Every AMG deliverable takes detection from this matrix and names its policy (B4-D6).
    AMG_ABUNDANCE, AMG_ABUNDANCE_POLICY = CTX.amg_abundance()
    AMG_FEATURE = None
    if AMG_SETTINGS["quality_summary"]:
        AMG_QUALITY = CTX.data_path(AMG_SETTINGS["quality_summary"])
    else:
        AMG_ROLE_NAMES = ("quality",) if AMG_SETTINGS["checkv_contamination"] else ("quality", "regions")
        AMG_FEATURE = bind_retained_feature(CTX, "representative_quality", AMG_ROLE_NAMES)
        AMG_QUALITY = AMG_FEATURE.files["quality"]
    # The default region table remains tied to the same source as the quality table.
    if AMG_SETTINGS["checkv_contamination"]:
        AMG_REGIONS = CTX.data_path(AMG_SETTINGS["checkv_contamination"])
    else:
        AMG_REGIONS = AMG_FEATURE.files["regions"] if AMG_FEATURE else None
    AMG_CATALOG, AMG_FLAGS, AMG_CONTEXT = CTX.amg_context_settings(AMG_SETTINGS)

    AMG_QUALITY_VERIFICATION = []
    if AMG_FEATURE:

        rule verify_quality_feature_for_amg_evidence:
            input:
                [*AMG_FEATURE.dependencies, *AMG_FEATURE.files.values()],
            output:
                CTX.work("amg_evidence", "quality_feature.verified.json"),
            log:
                CTX.log("amg_evidence", "shared", "verify_quality_feature.log"),
            benchmark:
                CTX.log("amg_evidence", "shared", "verify_quality_feature.benchmark.tsv"),
            conda:
                CTX.env("core-python")
            resources:
                mem_mb=128,
                runtime=5,
            params:
                script=CTX.script("lib/retained_feature_receipt.py"),
                binding=AMG_FEATURE.json_binding(),
            shell:
                "python {params.script:q} --binding {params.binding:q} --out {output:q} > {log:q} 2>&1"

        AMG_QUALITY_VERIFICATION = list(rules.verify_quality_feature_for_amg_evidence.output)

    rule evidence_amg:
        input:
            annotations=AMG_ANNOTATIONS,
            quality=AMG_QUALITY,
            quality_verification=AMG_QUALITY_VERIFICATION,
            regions=[AMG_REGIONS] if AMG_REGIONS else [],
            abundance=AMG_ABUNDANCE,
            catalog=[AMG_CATALOG] if AMG_CATALOG else [],
            flags=[AMG_FLAGS] if AMG_FLAGS else [],
        output:
            genes=CTX.result("amg_evidence", "genes.tsv"),
            votu=CTX.result("amg_evidence", "votu_summary.tsv"),
            qc=CTX.result("amg_evidence", "qc_summary.tsv"),
            carriers=CTX.result("amg_evidence", "carrier_selection.tsv"),
            status=CTX.result("amg_evidence", "status.json"),
        log:
            CTX.log("amg_evidence", "shared", "evidence.log"),
        benchmark:
            CTX.log("amg_evidence", "shared", "evidence.benchmark.tsv")
        conda:
            CTX.env("core-python")
        resources:
            mem_mb=8000,
            runtime=60,
            sample_slots=1,
        params:
            script=str(CTX.repo / "modules/amg_evidence/scripts/guarded_evidence.py"),
            helper=str(CTX.repo / "modules/amg_evidence/scripts/build_joint_amg_evidence.py"),
            contamination=AMG_SETTINGS["max_contamination"],
            catalog=AMG_CATALOG or "",
            regions=AMG_REGIONS or "",
            flags=AMG_FLAGS or "",
            end_window=AMG_CONTEXT[0],
            mobile_window=AMG_CONTEXT[1],
            mobile_pattern=AMG_CONTEXT[2],
            demote=AMG_CONTEXT[3],
            carriers=AMG_CONTEXT[4],
            abundance_policy=AMG_ABUNDANCE_POLICY,
        shell:
            "python {params.script:q} amg --script {params.helper:q} --annotations {input.annotations:q} --checkv {input.quality:q} --abundance {input.abundance:q} --abundance-policy {params.abundance_policy} --output {output.genes:q} --votu-summary {output.votu:q} --qc-summary {output.qc:q} --carriers {output.carriers:q} --status {output.status:q} --max-contamination {params.contamination} "
            "--catalog={params.catalog:q} --checkv-regions={params.regions:q} --flags={params.flags:q} --end-window {params.end_window} --mobile-window {params.mobile_window} --mobile-pattern {params.mobile_pattern:q} "
            "--demote-likely-bacterial {params.demote} --likely-bacterial-carriers {params.carriers} > {log:q} 2>&1"

    CTX.targets.extend(list(rules.evidence_amg.output))
