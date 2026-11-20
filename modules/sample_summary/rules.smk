"""Descriptive per-sample and catalog tables from whichever upstream modules are enabled."""

import json
import shlex

if CTX.enabled("sample_summary"):
    # Table -> upstream module whose enabled state decides whether the table exists.
    _summary_modules = {
        "qc": "qc",
        "candidate_support": "viral_detection",
        "viral_quality": "viral_quality",
        "catalog": "viral_catalog",
    }
    _summary_tables = [t for t, m in _summary_modules.items() if CTX.enabled(m)]
    _summary_skipped = {t: "disabled" for t, m in _summary_modules.items() if not CTX.enabled(m)}
    _summary_inputs = []

    # Assembly statistics: produced contigs, or contigs supplied for every sample, else unavailable.
    _summary_origin = "produced" if CTX.enabled("assembly") else "supplied"
    _summary_contigs = {}
    _supplied = [s for s in CTX.samples if CTX.sample_rows[s].get("contigs")]
    if not CTX.enabled("assembly") and _supplied and len(_supplied) != len(CTX.samples):
        raise ValueError("sample_summary: contigs are supplied for only some samples; supply all or none")
    if CTX.enabled("assembly") or _supplied:
        _summary_contigs = {s: CTX.contigs(s) for s in CTX.samples}
        _summary_tables.append("assembly")
    else:
        _summary_skipped["assembly"] = "unavailable"
    _sample_feature_bindings, _sample_feature_views = CTX.sample_summary_bindings(_summary_tables)
    _sample_feature_outputs = []
    _sample_summary_script = str(CTX.repo / "modules/sample_summary/scripts/build.py")
    _sample_summary_routing = ""
    if _sample_feature_bindings:
        _summary_inputs.extend(
            path for product in _sample_feature_bindings.values() for path in product["files"].values()
        )
        _sample_feature_outputs = [
            CTX.result("sample_summary", name)
            for name in ("sample_features.tsv", "sample_features.status.json")
        ]
        _sample_summary_script = str(CTX.repo / "modules/sample_summary/scripts/route_sample_summary.py")
        _sample_summary_routing = (
            f" --products {shlex.quote(json.dumps(_sample_feature_bindings, sort_keys=True))}"
            f" --legacy-views {shlex.quote(json.dumps(_sample_feature_views, sort_keys=True))}"
        )
    if "assembly" not in _sample_feature_views:
        _summary_inputs.extend(_summary_contigs.values())
        if CTX.enabled("assembly"):
            _summary_inputs.extend(CTX.result("assembly", s, "status.json") for s in CTX.samples)

    for _s in CTX.samples:
        if "qc" in _summary_tables and "qc" not in _sample_feature_views:
            _summary_inputs.append(CTX.result("qc", _s, "fastp.json"))
            _summary_inputs.append(CTX.result("qc", _s, "status.json"))
        if "candidate_support" in _summary_tables and "candidate_support" not in _sample_feature_views:
            _summary_inputs.append(CTX.result("viral_detection", _s, "sources.tsv"))
            _summary_inputs.append(CTX.result("viral_detection", _s, "status.json"))
        if "viral_quality" in _summary_tables and "viral_quality" not in _sample_feature_views:
            _summary_inputs.append(CTX.result("viral_quality", _s, "decisions.tsv"))
            _summary_inputs.append(CTX.result("viral_quality", _s, "status.json"))

    _summary_catalog = ""
    if "catalog" in _summary_tables:
        _summary_catalog = CTX.catalog()
        _summary_inputs.append(_summary_catalog)
        _summary_inputs.append(CTX.result("viral_catalog", "clusters.tsv"))
        _summary_inputs.append(CTX.result("viral_catalog", "status.json"))

    _summary_outputs = [CTX.result("sample_summary", f"{t}.tsv") for t in _summary_tables]
    _summary_status = CTX.result("sample_summary", "status.json")
    CTX.targets.append(_summary_status)

    rule sample_summary_tables:
        input:
            _summary_inputs,
        output:
            tables=[*_summary_outputs, *_sample_feature_outputs],
            status=_summary_status,
        log:
            CTX.log("sample_summary", "shared", "build.log"),
        benchmark:
            CTX.log("sample_summary", "shared", "build.benchmark.tsv")
        conda:
            CTX.env("core-python")
        threads: 1
        resources:
            mem_mb=4000,
            runtime=30,
        params:
            script=_sample_summary_script,
            routing=_sample_summary_routing,
            samples=json.dumps(CTX.samples),
            results=CTX.result(""),
            out=CTX.result("sample_summary"),
            tables=" ".join(_summary_tables),
            skipped=json.dumps(_summary_skipped),
            contigs=json.dumps(_summary_contigs),
            origin=_summary_origin,
            catalog=_summary_catalog,
        shell:
            "python {params.script:q} --samples {params.samples:q} --results {params.results:q} "
            "--output {params.out:q} --tables {params.tables} --skipped {params.skipped:q} "
            "--contigs {params.contigs:q} --assembly-origin {params.origin:q} "
            "--catalog={params.catalog:q}{params.routing} > {log:q} 2>&1"
