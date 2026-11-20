"""Publish independent reports from retained observations."""

if CTX.enabled("taxonomy_composition"):
    _composition_settings = CTX.module("taxonomy_composition")
    _composition_keys = ("annotation", "abundance", "summary_status", "sources")
    if not all(_composition_settings[key] for key in _composition_keys):
        raise ValueError(
            "taxonomy_composition requires retained annotation, abundance, summary_status and sources"
        )
    _composition_inputs = {key: CTX.data_path(_composition_settings[key]) for key in _composition_keys}

    rule summarize_taxonomy_composition:
        input:
            **_composition_inputs,
        output:
            table=ensure(
                CTX.result("taxonomy_composition", "taxonomy_composition_by_sample.tsv"), non_empty=True
            ),
            status=ensure(CTX.result("taxonomy_composition", "taxonomy_status.json"), non_empty=True),
        log:
            CTX.log("taxonomy_composition", "summary.log"),
        benchmark:
            CTX.log("taxonomy_composition", "summary.benchmark.tsv")
        conda:
            CTX.env("core-python")
        params:
            script=str(REPO / "modules/taxonomy_composition/scripts/run.py"),
            out=CTX.result("taxonomy_composition"),
        shell:
            "python {params.script:q} --annotation {input.annotation:q} --abundance {input.abundance:q} "
            "--summary-status {input.summary_status:q} --sources {input.sources:q} "
            "--output {params.out:q} > {log:q} 2>&1"

    CTX.targets.extend(list(rules.summarize_taxonomy_composition.output))
