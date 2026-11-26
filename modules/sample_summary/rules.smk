"""Descriptive per-sample and catalog tables from whichever upstream modules are enabled."""

import json
import shlex

if CTX.enabled("sample_summary"):
    _sample_feature_bindings, _sample_feature_views = CTX.sample_summary_bindings()
    _summary_catalog_product = CTX.sample_summary_catalog()
    _summary_catalog = _summary_catalog_product.get("sequence_file", "")
    # The aggregate catalog table keeps its historical position among the sample views.
    _ordered_sample_views = ("qc", "candidate_support", "viral_quality", "catalog")
    _available_views = set(_sample_feature_views)
    if _summary_catalog_product:
        _available_views.add("catalog")
    _summary_tables = [name for name in _ordered_sample_views if name in _available_views]
    _summary_skipped = {name: "disabled" for name in _ordered_sample_views if name not in _available_views}
    _summary_inputs = list(_summary_catalog_product.values())

    _summary_origin = "produced" if "assembly" in _sample_feature_views else "supplied"
    _summary_contigs = {}
    if "assembly" in _sample_feature_views:
        _summary_tables.append("assembly")
    else:
        _supplied = [s for s in CTX.samples if CTX.sample_rows[s].get("contigs")]
        if _supplied and len(_supplied) != len(CTX.samples):
            raise ValueError("sample_summary: contigs are supplied for only some samples; supply all or none")
        if _supplied:
            _summary_contigs = {s: CTX.contigs(s) for s in CTX.samples}
            _summary_inputs.extend(_summary_contigs.values())
            _summary_tables.append("assembly")
        else:
            _summary_skipped["assembly"] = "unavailable"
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
            # The whole option or nothing: Snakemake renders an empty {x:q} as nothing, not ''.
            catalog=shlex.join(["--catalog", _summary_catalog]) if _summary_catalog else "",
            catalog_product=(
                shlex.quote(json.dumps(_summary_catalog_product, sort_keys=True))
                if _summary_catalog_product
                else ""
            ),
            catalog_product_flag=" --catalog-product " if _summary_catalog_product else "",
        shell:
            "python {params.script:q} --samples {params.samples:q} --results {params.results:q} "
            "--output {params.out:q} --tables {params.tables} --skipped {params.skipped:q} "
            "--contigs {params.contigs:q} --assembly-origin {params.origin:q} "
            "{params.catalog}{params.catalog_product_flag}{params.catalog_product}"
            "{params.routing} > {log:q} 2>&1"
