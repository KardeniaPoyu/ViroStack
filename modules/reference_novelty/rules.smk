"""Publish independent reports from retained observations."""

if CTX.enabled("reference_novelty"):
    _novelty_settings = CTX.module("reference_novelty")
    _novelty_keys = ("annotation", "abundance", "summary_status", "sources")
    if not all(_novelty_settings[key] for key in _novelty_keys):
        raise ValueError(
            "reference_novelty requires retained annotation, abundance, summary_status and sources"
        )
    _novelty_inputs = {key: CTX.data_path(_novelty_settings[key]) for key in _novelty_keys}

    rule summarize_reference_novelty:
        input:
            **_novelty_inputs,
        output:
            votu=ensure(CTX.result("reference_novelty", "novelty_by_votu.tsv"), non_empty=True),
            sample=ensure(CTX.result("reference_novelty", "novelty_by_sample.tsv"), non_empty=True),
            manifest=ensure(CTX.result("reference_novelty", "novelty_threshold_manifest.tsv"), non_empty=True),
            status=ensure(CTX.result("reference_novelty", "imgvr_status.json"), non_empty=True),
        log:
            CTX.log("reference_novelty", "summary.log"),
        benchmark:
            CTX.log("reference_novelty", "summary.benchmark.tsv")
        conda:
            CTX.env("core-python")
        params:
            script=str(REPO / "modules/reference_novelty/scripts/run.py"),
            out=CTX.result("reference_novelty"),
            identity=_novelty_settings["imgvr_identity_percent"],
            coverage=_novelty_settings["imgvr_query_coverage_percent"],
        shell:
            "python {params.script:q} --annotation {input.annotation:q} --abundance {input.abundance:q} "
            "--summary-status {input.summary_status:q} --sources {input.sources:q} "
            "--output {params.out:q} --identity {params.identity:q} --coverage {params.coverage:q} > {log:q} 2>&1"

    CTX.targets.extend(list(rules.summarize_reference_novelty.output))
