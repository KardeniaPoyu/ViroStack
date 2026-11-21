"""Compatibility reports produced from the shared annotation view."""

import json
import shlex

if CTX.enabled("result_summary"):

    rule publish_summary_legacy_reports:
        input:
            handoff=_summary_handoff,
            annotation=_summary_annotation,
            abundance=_summary_abundance,
        output:
            status=CTX.result("result_summary", "status.json"),
            lifestyle=CTX.result("result_summary", "lifestyle_by_sample.tsv"),
            lifestyle_summary=CTX.result("result_summary", "lifestyle_summary.tsv"),
            host=CTX.result("result_summary", "host_coupling.tsv"),
            host_summary=CTX.result("result_summary", "host_coupling_aggregates.tsv"),
        log:
            CTX.log("result_summary", "shared", "legacy_reports.log"),
        benchmark:
            CTX.log("result_summary", "shared", "legacy_reports.benchmark.tsv")
        conda:
            CTX.env("core-python")
        params:
            script=str(CTX.repo / "modules/result_summary/scripts/publish_summary_reports.py"),
            outdir=CTX.result("result_summary"),
        shell:
            "python {params.script:q} --handoff {input.handoff:q} --outdir {params.outdir:q} > {log:q} 2>&1"

    _virome_ext = _summary_options["extensions"]
    _summary_state = CTX.result("result_summary", "status.json")
    _summary_source_table = CTX.result("result_summary", "sources.tsv")
    _ext_out = CTX.result("result_summary", "extensions")
    _has_taxonomy = any(k in _summary_sources for k in ("genomad", "phabox")) or all(
        k in _summary_sources for k in ("imgvr", "imgvr_metadata")
    )
    _has_host = any(
        k in _summary_sources for k in ("iphop", "iphop_record", "phabox", "crispropendb")
    ) or all(k in _summary_sources for k in ("imgvr", "imgvr_metadata"))
    _has_abundance = all(k in _summary_sources for k in ("counts", "tpm", "rpkm", "mean_depth"))
    if (
        any(
            _virome_ext[k]
            for k in (
                "taxonomy_composition",
                "imgvr_comparison",
                "amg_context",
                "amg_summary",
            )
        )
        and not _has_abundance
    ):
        raise ValueError("Selected result_summary extensions require abundance matrices")
    if _virome_ext["taxonomy_composition"] and not _has_taxonomy:
        raise ValueError("Taxonomy composition requires geNomAD, PhaBOX, or IMG/VR metadata")
    if _virome_ext["imgvr_comparison"] and "imgvr" not in _summary_sources:
        raise ValueError("IMG/VR comparison requires an enabled or imported IMG/VR search")
    if _virome_ext["lifestyle_evidence"] and "phabox" not in _summary_sources:
        raise ValueError("Lifestyle evidence requires PhaBOX")
    if any(_virome_ext[k] for k in ("host_evidence", "amg_host")) and not _has_host:
        raise ValueError("Host evidence requires an observed host prediction source")
    if (
        not 0 < _virome_ext["imgvr_identity_percent"] <= 100
        or not 0 < _virome_ext["imgvr_query_coverage_percent"] <= 100
    ):
        raise ValueError("IMG/VR thresholds (taxonomy rule and comparison) must be in (0,100]")
    if _virome_ext["amg_neighbor_window"] < 1:
        raise ValueError("AMG neighbor window must be positive")
    _ext_amg = None
    if any(_virome_ext[k] for k in ("amg_context", "amg_summary", "amg_host")):
        if _virome_ext["amg_genes"]:
            _ext_amg = CTX.data_path(_virome_ext["amg_genes"])
        elif CTX.enabled("amg_evidence"):
            _ext_amg = CTX.result("amg_evidence", "genes.tsv")
            # The AMG tables take detection from the matrix amg_evidence reads; a summary bound to
            # another matrix stops (CFG020, audit V30). An imported gene table is checked at run time.
            CTX.amg_summary_abundance(_summary_sources.get("tpm"))
        else:
            raise ValueError(
                "Selected AMG extension requires amg_evidence or an explicit AMG genes table"
            )
    _ext_dramv = None
    if _virome_ext["amg_context"]:
        _ext_dramv = CTX.dramv_annotations()
    if _virome_ext["taxonomy_composition"]:

        rule summary_taxonomy_composition:
            input:
                annotation=_summary_annotation,
                abundance=_summary_abundance,
                status=_summary_state,
                sources=_summary_source_table,
            output:
                table=CTX.result(
                    "result_summary",
                    "extensions",
                    "taxonomy_composition_by_sample.tsv",
                ),
                status=CTX.result("result_summary", "extensions", "taxonomy_status.json"),
            log:
                CTX.log("result_summary", "shared", "taxonomy_composition.log"),
            benchmark:
                CTX.log("result_summary", "shared", "taxonomy_composition.benchmark.tsv")
            conda:
                CTX.env("core-python")
            params:
                script=str(CTX.repo / "modules/taxonomy_composition/scripts/run.py"),
                out=_ext_out,
            shell:
                "python {params.script:q} --annotation {input.annotation:q} --abundance {input.abundance:q} --summary-status {input.status:q} --sources {input.sources:q} --output {params.out:q} > {log:q} 2>&1"

    CTX.targets.extend(
        selected_outputs({"summary_taxonomy_composition": _virome_ext["taxonomy_composition"]})
    )
    if _virome_ext["imgvr_comparison"]:

        rule summary_imgvr_comparison:
            input:
                annotation=_summary_annotation,
                abundance=_summary_abundance,
                status=_summary_state,
                sources=_summary_source_table,
            output:
                votu=CTX.result("result_summary", "extensions", "novelty_by_votu.tsv"),
                sample=CTX.result("result_summary", "extensions", "novelty_by_sample.tsv"),
                manifest=CTX.result("result_summary", "extensions", "novelty_threshold_manifest.tsv"),
                status=CTX.result("result_summary", "extensions", "imgvr_status.json"),
            log:
                CTX.log("result_summary", "shared", "imgvr_comparison.log"),
            benchmark:
                CTX.log("result_summary", "shared", "imgvr_comparison.benchmark.tsv")
            conda:
                CTX.env("core-python")
            params:
                script=str(CTX.repo / "modules/reference_novelty/scripts/run.py"),
                out=_ext_out,
                identity=_virome_ext["imgvr_identity_percent"],
                coverage=_virome_ext["imgvr_query_coverage_percent"],
            shell:
                "python {params.script:q} --annotation {input.annotation:q} --abundance {input.abundance:q} --summary-status {input.status:q} --sources {input.sources:q} --output {params.out:q} --identity {params.identity} --coverage {params.coverage} > {log:q} 2>&1"

    CTX.targets.extend(selected_outputs({"summary_imgvr_comparison": _virome_ext["imgvr_comparison"]}))
    if _virome_ext["lifestyle_evidence"]:

        rule summary_lifestyle_evidence:
            input:
                annotation=_summary_annotation,
                abundance=_summary_abundance,
                status=_summary_state,
                sources=_summary_source_table,
            output:
                evidence=CTX.result("result_summary", "extensions", "lifestyle_tool_evidence.tsv"),
                consensus=CTX.result("result_summary", "extensions", "lifestyle_consensus.tsv"),
                status=CTX.result("result_summary", "extensions", "lifestyle_status.json"),
            log:
                CTX.log("result_summary", "shared", "lifestyle_evidence.log"),
            benchmark:
                CTX.log("result_summary", "shared", "lifestyle_evidence.benchmark.tsv")
            conda:
                CTX.env("core-python")
            params:
                script=str(CTX.repo / "modules/lifestyle_summary/scripts/evidence.py"),
                out=_ext_out,
            shell:
                "python {params.script:q} --annotation {input.annotation:q} --abundance {input.abundance:q} --summary-status {input.status:q} --sources {input.sources:q} --output {params.out:q} > {log:q} 2>&1"

    CTX.targets.extend(
        selected_outputs({"summary_lifestyle_evidence": _virome_ext["lifestyle_evidence"]})
    )
    if _virome_ext["host_evidence"]:

        rule summary_host_evidence:
            input:
                annotation=_summary_annotation,
                abundance=_summary_abundance,
                status=_summary_state,
                sources=_summary_source_table,
            output:
                evidence=CTX.result("result_summary", "extensions", "host_evidence.tsv"),
                consensus=CTX.result("result_summary", "extensions", "host_consensus.tsv"),
                sankey=CTX.result("result_summary", "extensions", "host_sankey.tsv"),
                status=CTX.result("result_summary", "extensions", "host_status.json"),
            log:
                CTX.log("result_summary", "shared", "host_evidence.log"),
            benchmark:
                CTX.log("result_summary", "shared", "host_evidence.benchmark.tsv")
            conda:
                CTX.env("core-python")
            params:
                script=str(CTX.repo / "modules/host_summary/scripts/evidence.py"),
                out=_ext_out,
            shell:
                "python {params.script:q} --annotation {input.annotation:q} --abundance {input.abundance:q} --summary-status {input.status:q} --sources {input.sources:q} --output {params.out:q} > {log:q} 2>&1"

    CTX.targets.extend(selected_outputs({"summary_host_evidence": _virome_ext["host_evidence"]}))
    if _virome_ext["amg_context"]:

        rule summary_amg_context:
            input:
                annotation=_summary_annotation,
                abundance=_summary_abundance,
                status=_summary_state,
                sources=_summary_source_table,
                amg=_ext_amg,
                dramv=_ext_dramv,
            output:
                context=CTX.result("result_summary", "extensions", "amg_context.tsv"),
                carrier=CTX.result("result_summary", "extensions", "amg_carrier_abundance.tsv"),
                status=CTX.result("result_summary", "extensions", "amg-context_status.json"),
            log:
                CTX.log("result_summary", "shared", "amg_context.log"),
            benchmark:
                CTX.log("result_summary", "shared", "amg_context.benchmark.tsv")
            conda:
                CTX.env("core-python")
            params:
                script=str(CTX.repo / "modules/amg_summary/scripts/context.py"),
                out=_ext_out,
                window=_virome_ext["amg_neighbor_window"],
            shell:
                "python {params.script:q} --annotation {input.annotation:q} --abundance {input.abundance:q} --summary-status {input.status:q} --sources {input.sources:q} --amg {input.amg:q} --dramv {input.dramv:q} --output {params.out:q} --window {params.window} > {log:q} 2>&1"

    CTX.targets.extend(selected_outputs({"summary_amg_context": _virome_ext["amg_context"]}))
    if _virome_ext["amg_summary"]:

        rule summary_amg_tiers:
            input:
                annotation=_summary_annotation,
                abundance=_summary_abundance,
                status=_summary_state,
                sources=_summary_source_table,
                amg=_ext_amg,
            output:
                tiers=CTX.result("result_summary", "extensions", "amg_tier_summary.tsv"),
                ko=CTX.result("result_summary", "extensions", "amg_ko_summary.tsv"),
                status=CTX.result("result_summary", "extensions", "amg-summary_status.json"),
            log:
                CTX.log("result_summary", "shared", "amg_summary.log"),
            benchmark:
                CTX.log("result_summary", "shared", "amg_summary.benchmark.tsv")
            conda:
                CTX.env("core-python")
            params:
                script=str(CTX.repo / "modules/amg_summary/scripts/tiers.py"),
                out=_ext_out,
            shell:
                "python {params.script:q} --annotation {input.annotation:q} --abundance {input.abundance:q} --summary-status {input.status:q} --sources {input.sources:q} --amg {input.amg:q} --output {params.out:q} > {log:q} 2>&1"

    CTX.targets.extend(selected_outputs({"summary_amg_tiers": _virome_ext["amg_summary"]}))
    if _virome_ext["amg_host"]:

        rule summary_amg_host:
            input:
                annotation=_summary_annotation,
                abundance=_summary_abundance,
                status=_summary_state,
                sources=_summary_source_table,
                amg=_ext_amg,
            output:
                table=CTX.result("result_summary", "extensions", "amg_host_summary.tsv"),
                status=CTX.result("result_summary", "extensions", "amg-host_status.json"),
            log:
                CTX.log("result_summary", "shared", "amg_host.log"),
            benchmark:
                CTX.log("result_summary", "shared", "amg_host.benchmark.tsv")
            conda:
                CTX.env("core-python")
            params:
                script=str(CTX.repo / "modules/amg_summary/scripts/hosts.py"),
                out=_ext_out,
            shell:
                "python {params.script:q} --annotation {input.annotation:q} --abundance {input.abundance:q} --summary-status {input.status:q} --sources {input.sources:q} --amg {input.amg:q} --output {params.out:q} > {log:q} 2>&1"

    CTX.targets.extend(selected_outputs({"summary_amg_host": _virome_ext["amg_host"]}))
