"""Evidence integration from explicitly bound or enabled upstream products."""

if CTX.enabled("amg_evidence"):
    AMG_SETTINGS = CTX.module("amg_evidence")
    AMG_ANNOTATIONS = evidence_annotations(AMG_SETTINGS)
    # Every AMG deliverable takes detection from this matrix and names its policy (B4-D6).
    AMG_ABUNDANCE, AMG_ABUNDANCE_POLICY = CTX.amg_abundance()
    if AMG_SETTINGS.get("quality_summary"):
        AMG_QUALITY = CTX.data_path(AMG_SETTINGS["quality_summary"])
    elif CTX.enabled("catalog_quality"):
        AMG_QUALITY = CTX.result("catalog_quality", "quality_summary.tsv")
    else:
        raise ValueError("AMG evidence requires representative-sequence CheckV quality_summary")
    # Host-region coordinates come from the same CheckV run as the quality table, or are named.
    if AMG_SETTINGS["checkv_contamination"]:
        AMG_REGIONS = CTX.data_path(AMG_SETTINGS["checkv_contamination"])
    elif not AMG_SETTINGS["quality_summary"] and CTX.enabled("catalog_quality"):
        AMG_REGIONS = CTX.result("catalog_quality", "contamination.tsv")
    else:
        AMG_REGIONS = None
    AMG_CATALOG, AMG_FLAGS, AMG_CONTEXT = amg_context_settings(AMG_SETTINGS)

    rule evidence_amg:
        input:
            annotations=AMG_ANNOTATIONS,
            quality=AMG_QUALITY,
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
            script=CTX.script("evidence/guarded_evidence.py"),
            helper=CTX.script("evidence/build_joint_amg_evidence.py"),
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
