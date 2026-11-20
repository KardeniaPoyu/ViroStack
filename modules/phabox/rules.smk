"""Publish catalog-bound columns from saved or native PhaBOX results."""

import json
import shlex

if CTX.enabled("phabox"):
    _phabox_settings = CTX.phabox_saved_settings()
    _phabox_catalog = CTX.input_product("viral_catalog")
    _phabox_module = REPO / "modules/phabox"
    if _phabox_settings["source"] == "native":
        if _phabox_settings["table"] or _phabox_settings["source_status"]:
            raise ValueError("phabox native mode does not accept a saved table or status")
        _phabox_table = CTX.result("phabox", "native.tsv")
        _phabox_source_status = CTX.result("phabox", "native.status.json")

        rule phabox_native:
            input:
                catalog=_phabox_catalog,
            output:
                native=ensure(CTX.result("phabox", "native.tsv"), non_empty=True),
                evidence=ensure(CTX.result("phabox", "evidence.tsv"), non_empty=True),
                status=ensure(CTX.result("phabox", "native.status.json"), non_empty=True),
            log:
                CTX.log("phabox", "native.log"),
            benchmark:
                CTX.log("phabox", "native.benchmark.tsv")
            conda:
                CTX.env("phabox")
            threads: 8
            resources:
                mem_mb=96000,
                runtime=1440,
            params:
                script=str(_phabox_module / "scripts/native_operation.py"),
                database=CTX.db("phabox"),
                out=CTX.result("phabox"),
                work=CTX.work("phabox", "native"),
                settings=json.dumps({"phabox_min_length_bp": _phabox_settings["phabox_min_length_bp"]}),
            shell:
                "python {params.script:q} --input {input.catalog:q} --database {params.database:q} "
                "--output {params.out:q} --work {params.work:q} --log {log:q} "
                "--threads {threads} --settings {params.settings:q} --status {output.status:q}"

    elif _phabox_settings["source"] == "saved":
        if not _phabox_settings["table"]:
            raise ValueError("phabox requires a saved table")
        _phabox_table = CTX.data_path(_phabox_settings["table"])
        _phabox_source_status = (
            CTX.data_path(_phabox_settings["source_status"])
            if _phabox_settings["source_status"]
            else None
        )
    else:
        raise ValueError("phabox source must be saved or native")

    rule publish_saved_phabox_features:
        input:
            catalog=_phabox_catalog,
            native=_phabox_table,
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
            script=str(_phabox_module / "scripts/publish.py"),
            source_status=(
                f" {shlex.join(['--source-status', _phabox_source_status])}" if _phabox_source_status else ""
            ),
        shell:
            "python {params.script:q} --catalog {input.catalog:q} --native {input.native:q} "
            "--table {output.table:q} --status {output.status:q}{params.source_status} > {log:q} 2>&1"

    CTX.targets.extend(list(rules.publish_saved_phabox_features.output))
