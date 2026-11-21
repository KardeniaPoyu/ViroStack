"""Descriptive virus/MAG join; no treatment statistics or inferred infections."""

import json
import re

if CTX.enabled("mag_virus_integration"):
    _mvi = CTX.module("mag_virus_integration")
    _mvi_saved, _mvi_saved_plan, _mvi_saved_files = CTX.mag_report_saved_bindings(_mvi)
    _mvi_meta = CTX.mvi_input(_mvi, "metadata")

    _mvi_tax_binding = None
    if _mvi["taxonomy"] or "taxonomy" in _mvi_saved:
        _mvi_tax = CTX.mag_report_input(_mvi, _mvi_saved, CTX.mvi_input, "taxonomy", lambda: None)
    else:
        _mvi_tax_binding = CTX.mag_report_native_input("taxonomy")
        _mvi_tax = _mvi_tax_binding.files["taxonomy"]
    if _mvi["virus_abundance"] or "virus_abundance" in _mvi_saved:
        _mvi_virus = CTX.mag_report_input(_mvi, _mvi_saved, CTX.mvi_input, "virus_abundance", lambda: None)
    elif _default_abundance_projection is not None:
        _mvi_virus = _default_abundance_projection
    else:
        _mvi_catalog, _mvi_abundance_binding = CTX.mag_report_viral_abundance()
        _mvi_virus = register_abundance_projection(
            CTX.work("mag_virus_integration", "virus_abundance.tsv"),
            _mvi_catalog,
            _mvi_abundance_binding,
            CTX.config["samples"],
        )

    _mvi_host_binding = None
    if _mvi["host_evidence"] or "host_evidence" in _mvi_saved:
        _mvi_host = CTX.mag_report_input(_mvi, _mvi_saved, CTX.mvi_input, "host_evidence", lambda: None)
    else:
        _mvi_host_binding = CTX.mag_report_native_input("host_evidence")
        _mvi_host = _mvi_host_binding.files["host_evidence"]
    _mvi_function_binding = None
    if _mvi["mag_function"] or "mag_function" in _mvi_saved:
        _mvi_func = CTX.mag_report_input(_mvi, _mvi_saved, CTX.mvi_input, "mag_function", lambda: None)
    else:
        _mvi_function_binding = CTX.mag_report_native_input("mag_function")
        _mvi_func = _mvi_function_binding.files["mag_function"]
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
    elif _mvi_function_binding is not None:
        _mvi_func_status = _mvi_function_binding.files["mag_function_status"]
    else:
        _mvi_func_status = None
    _mvi_ab = [CTX.data_path(p) for p in _mvi["mag_abundance"]]
    _mvi_ab = _mvi_ab or _mvi_saved.get("mag_abundance", [])
    if not _mvi_ab and CTX.enabled("mag_abundance"):
        _mvi_ab = expand(CTX.result("mag_abundance", "{sample}", "abundance.tsv"), sample=CTX.samples)
    if not _mvi_ab:
        raise ValueError("mag_virus_integration requires per-sample mag_abundance")
    _mvi_native_bindings = {
        role: binding
        for role, binding in (
            ("taxonomy", _mvi_tax_binding),
            ("function", _mvi_function_binding),
            ("host", _mvi_host_binding),
        )
        if binding is not None
    }
    _mvi_validation = (
        [CTX.work("mag_virus_integration", "verified_taxonomy.json")] if _mvi_tax_binding else []
    )
    if _mvi_native_bindings:

        rule mag_virus_verify_retained_input:
            input:
                lambda wc: [
                    *_mvi_native_bindings[wc.role].dependencies,
                    *_mvi_native_bindings[wc.role].files.values(),
                ],
            output:
                ensure(CTX.work("mag_virus_integration", "verified_{role}.json"), non_empty=True),
            log:
                CTX.log("mag_virus_integration", "shared", "verify_{role}.log"),
            benchmark:
                CTX.log("mag_virus_integration", "shared", "verify_{role}.benchmark.tsv")
            wildcard_constraints:
                role="|".join(re.escape(role) for role in _mvi_native_bindings),
            conda:
                CTX.env("core-python")
            params:
                script=CTX.script("lib/retained_feature_receipt.py"),
                binding=lambda wc: _mvi_native_bindings[wc.role].json_binding(),
            shell:
                "python {params.script:q} --binding {params.binding:q} --out {output:q} > {log:q} 2>&1"

    if _mvi_saved_files:
        _mvi_marker = CTX.work("mag_virus_integration", "verified_inputs.json")
        _mvi_validation.append(_mvi_marker)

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
            validated=_mvi_validation
            + [
                CTX.work("mag_virus_integration", f"verified_{role}.json")
                for role in ("function", "host")
                if role in _mvi_native_bindings
            ],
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
