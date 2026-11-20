"""Publish catalog-bound columns from a saved PhaBOX table."""

import shlex

if CTX.enabled("phabox"):
    _phabox_saved = CTX.phabox_saved_settings()
    if not _phabox_saved["table"]:
        raise ValueError("phabox requires a saved table")
    _phabox_source_status = (
        CTX.data_path(_phabox_saved["source_status"]) if _phabox_saved["source_status"] else None
    )

    rule publish_saved_phabox_features:
        input:
            catalog=CTX.input_product("viral_catalog"),
            native=CTX.data_path(_phabox_saved["table"]),
            source_status=[_phabox_source_status] if _phabox_source_status else [],
        output:
            table=ensure(CTX.result("phabox", "features.tsv"), non_empty=True),
            status=ensure(CTX.result("phabox", "status.json"), non_empty=True),
        log:
            CTX.log("phabox", "publish.log"),
        benchmark:
            CTX.log("phabox", "publish.benchmark.tsv")
        conda:
            CTX.env("core-python")
        params:
            script=str(REPO / "modules/phabox/scripts/publish.py"),
            source_status=(
                f" {shlex.join(['--source-status', _phabox_source_status])}" if _phabox_source_status else ""
            ),
        shell:
            "python {params.script:q} --catalog {input.catalog:q} --native {input.native:q} "
            "--table {output.table:q} --status {output.status:q}{params.source_status} > {log:q} 2>&1"

    CTX.targets.extend(list(rules.publish_saved_phabox_features.output))
