"""Compatibility reports produced from the shared annotation view."""

import json
import shlex

if CTX.enabled("result_summary"):
    _summary_copies, _summary_recomputed = CTX.summary_report_copies(_summary_sources, _summary_imports)

    rule publish_summary_legacy_reports:
        input:
            handoff=_summary_handoff,
            annotation=_summary_annotation,
            abundance=_summary_abundance,
            copies=[path for files in _summary_copies.values() for path in files.values()],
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
            copies=json.dumps(_summary_copies, sort_keys=True),
            recomputed="".join(f" --recompute {branch}" for branch in _summary_recomputed),
        shell:
            "python {params.script:q} --handoff {input.handoff:q} --outdir {params.outdir:q} "
            "--copies {params.copies:q}{params.recomputed} > {log:q} 2>&1"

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
