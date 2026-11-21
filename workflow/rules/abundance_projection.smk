"""Publish long views of bound abundance bundles for workflow consumers."""

import json
import re
import shlex


def abundance_projection_inputs(wildcards):
    catalog, binding, metadata = _abundance_projections[wildcards.projection]
    return [
        *([catalog.manifest] if catalog.manifest else []),
        *binding["files"].values(),
        *([binding["status"]] if binding.get("status") else []),
        *binding.get("markers", {}).values(),
        *([metadata] if metadata else []),
    ]


def abundance_projection_arguments(wildcards):
    catalog, _, metadata = _abundance_projections[wildcards.projection]
    fields = {"--catalog-manifest": catalog.manifest, "--metadata": metadata}
    return shlex.join([item for flag, value in fields.items() if value for item in (flag, value)])


if _abundance_projections:

    rule publish_abundance_projection:
        input:
            catalog=lambda wc: _abundance_projections[wc.projection][0].sequence_file,
            sources=abundance_projection_inputs,
        output:
            table=ensure(str(CTX.run / "{projection}"), non_empty=True),
        log:
            CTX.log("abundance_projection", "{projection}.log"),
        benchmark:
            CTX.log("abundance_projection", "{projection}.benchmark.tsv")
        wildcard_constraints:
            projection="|".join(re.escape(path) for path in _abundance_projections),
        conda:
            CTX.env("core-python")
        params:
            script=CTX.script("lib/project_abundance_set.py"),
            binding=lambda wc: json.dumps(_abundance_projections[wc.projection][1], sort_keys=True),
            optional=abundance_projection_arguments,
        shell:
            "python {params.script:q} --catalog {input.catalog:q} --binding {params.binding:q} {params.optional} --output {output.table:q} > {log:q} 2>&1"
