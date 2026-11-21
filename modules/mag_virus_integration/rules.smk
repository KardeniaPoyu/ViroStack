"""Descriptive virus/MAG join; no treatment statistics or inferred infections."""

import json

if CTX.enabled("mag_virus_integration"):
    _mvi = CTX.module("mag_virus_integration")
    _mvi_saved, _mvi_saved_plan, _mvi_saved_files = CTX.mag_report_saved_bindings(_mvi)
    _mvi_meta = CTX.mvi_input(_mvi, "metadata")

    _mvi_tax = CTX.mag_report_input(
        _mvi,
        _mvi_saved,
        CTX.mvi_input,
        "taxonomy",
        lambda: (
            CTX.result("mag_catalog", "taxonomy", "mag_taxonomy.tsv")
            if CTX.enabled("mag_catalog") and CTX.module("mag_catalog")["taxonomy"]
            else None
        ),
    )
    if _mvi["virus_abundance"] or "virus_abundance" in _mvi_saved:
        _mvi_virus = CTX.mag_report_input(_mvi, _mvi_saved, CTX.mvi_input, "virus_abundance", lambda: None)
    elif CTX.enabled("result_summary"):
        # Existing projects record this compatibility path in their join provenance.
        _mvi_virus = CTX.result("result_summary", "abundance.tsv")
    else:
        _mvi_catalog, _mvi_abundance_binding = CTX.mag_report_viral_abundance()
        _mvi_virus = CTX.work("mag_virus_integration", "virus_abundance.tsv")
        _mvi_optional_input_flags = [
            token
            for flag, value in (
                ("--catalog-manifest", _mvi_catalog.manifest),
                ("--metadata", CTX.config["samples"]),
            )
            if value
            for token in (flag, value)
        ]

        rule project_mag_report_virus_abundance:
            input:
                catalog=_mvi_catalog.sequence_file,
                catalog_manifest=[_mvi_catalog.manifest] if _mvi_catalog.manifest else [],
                abundance=list(_mvi_abundance_binding["files"].values()),
                metadata=[CTX.config["samples"]] if CTX.config["samples"] else [],
            output:
                table=ensure(CTX.work("mag_virus_integration", "virus_abundance.tsv"), non_empty=True),
            log:
                CTX.log("mag_virus_integration", "shared", "virus_abundance.log"),
            benchmark:
                CTX.log("mag_virus_integration", "shared", "virus_abundance.benchmark.tsv")
            conda:
                CTX.env("core-python")
            params:
                script=str(CTX.repo / "modules/mag_virus_integration/scripts/project_virus_abundance.py"),
                binding=json.dumps(_mvi_abundance_binding, sort_keys=True),
                optional=shlex.join(_mvi_optional_input_flags),
            shell:
                "python {params.script:q} --catalog {input.catalog:q} --binding {params.binding:q} "
                "{params.optional} --output {output.table:q} > {log:q} 2>&1"

    _mvi_host = CTX.mag_report_input(
        _mvi,
        _mvi_saved,
        CTX.mvi_input,
        "host_evidence",
        lambda: (
            CTX.result("host_prediction", "virus_host_evidence.tsv")
            if CTX.enabled("host_prediction")
            else None
        ),
    )
    _mvi_func = CTX.mag_report_input(
        _mvi,
        _mvi_saved,
        CTX.mvi_input,
        "mag_function",
        lambda: (
            CTX.result("mag_annotation", "mag_function.tsv") if CTX.enabled("mag_annotation") else None
        ),
    )
    if _mvi["function_adapter"] not in ("legacy", "typed"):
        raise ValueError("mag_virus_integration.function_adapter must be legacy or typed")
    # Only pair a status with its selected source. A historical import may have no pair-level record.
    if _mvi["mag_function_status"] is not None:
        if not _mvi["mag_function"] or _mvi["function_adapter"] != "typed":
            raise ValueError(
                "mag_virus_integration.mag_function_status requires a mag_function import and typed adapter"
            )
        _mvi_func_status = CTX.data_path(_mvi["mag_function_status"])
    elif "mag_function" in _mvi_saved:
        _mvi_func_status = _mvi_saved.get("mag_function_status")
    else:
        _mvi_func_status = (
            CTX.result("mag_annotation", "mag_function_status.tsv")
            if not _mvi["mag_function"] and CTX.enabled("mag_annotation")
            else None
        )
    _mvi_ab = [CTX.data_path(p) for p in _mvi["mag_abundance"]]
    _mvi_ab = _mvi_ab or _mvi_saved.get("mag_abundance", [])
    if not _mvi_ab and CTX.enabled("mag_abundance"):
        _mvi_ab = expand(CTX.result("mag_abundance", "{sample}", "abundance.tsv"), sample=CTX.samples)
    if not _mvi_ab:
        raise ValueError("mag_virus_integration requires per-sample mag_abundance")
    _mvi_validation = []
    if _mvi_saved_files:
        _mvi_marker = CTX.work("mag_virus_integration", "verified_inputs.json")
        _mvi_validation = [_mvi_marker]

        rule mag_virus_validate_saved_inputs:
            input:
                _mvi_saved_files,
            output:
                _mvi_marker,
            log:
                CTX.log("mag_virus_integration", "shared", "validate.log"),
            conda:
                CTX.env("core-python")
            params:
                script=str(CTX.repo / "modules/mag_virus_integration/scripts/check_saved_inputs.py"),
                binding=json.dumps(_mvi_saved_plan, sort_keys=True),
            shell:
                "python {params.script:q} --binding {params.binding:q} --output {output:q} > {log:q} 2>&1"

    rule mag_virus_matrix:
        input:
            metadata=_mvi_meta,
            taxonomy=_mvi_tax,
            abundance=_mvi_ab,
            validated=_mvi_validation,
        output:
            matrix=CTX.result("mag_virus_integration", "mag_matrix.tsv"),
            unmapped=CTX.result("mag_virus_integration", "unmapped.tsv"),
            provenance=CTX.result("mag_virus_integration", "matrix.provenance.json"),
        log:
            CTX.log("mag_virus_integration", "shared", "matrix.log"),
        benchmark:
            CTX.log("mag_virus_integration", "shared", "matrix.benchmark.tsv")
        conda:
            CTX.env("core-python")
        params:
            script=CTX.script("integration/integrate_mag_virome.py"),
        shell:
            "python {params.script:q} matrix --metadata {input.metadata:q} --taxonomy {input.taxonomy:q} --abundance {input.abundance:q} --output {output.matrix:q} --provenance {output.provenance:q} > {log:q} 2>&1"

    rule mag_virus_join:
        input:
            evidence=_mvi_host,
            mag=rules.mag_virus_matrix.output.matrix,
            virus=_mvi_virus,
            taxonomy=_mvi_tax,
            function=_mvi_func,
            function_status=[_mvi_func_status] if _mvi_func_status else [],
            validated=_mvi_validation,
        output:
            joined=CTX.result("mag_virus_integration", "virus_mag_by_sample.tsv"),
            edges=CTX.result("mag_virus_integration", "virus_mag_edges.tsv"),
            unmatched=CTX.result("mag_virus_integration", "host_predictions_not_MAG_specific.tsv"),
            function=CTX.result("mag_virus_integration", "mag_function_evidence.tsv"),
            manifest=CTX.result("mag_virus_integration", "deliverables.tsv"),
            provenance=CTX.result("mag_virus_integration", "join.provenance.json"),
            status=CTX.result("mag_virus_integration", "status.json"),
        log:
            CTX.log("mag_virus_integration", "shared", "join.log"),
        benchmark:
            CTX.log("mag_virus_integration", "shared", "join.benchmark.tsv")
        conda:
            CTX.env("core-python")
        params:
            script=CTX.script("integration/integrate_mag_virome.py"),
            out=CTX.result("mag_virus_integration"),
            function_adapter=" --function-adapter typed" if _mvi["function_adapter"] == "typed" else "",
            # Leading space so the command with an explicit function table stays as it was.
            function_status=(
                f" {shlex.join(['--function-status', _mvi_func_status])}" if _mvi_func_status else ""
            ),
        shell:
            "python {params.script:q} hosts --evidence {input.evidence:q} --mag-abundance {input.mag:q} --virus-abundance {input.virus:q} --taxonomy {input.taxonomy:q} --function {input.function:q}{params.function_status}{params.function_adapter} --output {params.out:q} --provenance {output.provenance:q} --status {output.status:q} > {log:q} 2>&1"

    CTX.targets.extend(list(rules.mag_virus_matrix.output) + list(rules.mag_virus_join.output))
