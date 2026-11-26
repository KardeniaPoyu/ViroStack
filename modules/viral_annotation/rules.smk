"""Selected annotation tools have independent dependencies and native evidence."""

import json
import shlex

if CTX.enabled("viral_annotation"):
    _annotation_settings = CTX.module("viral_annotation")
    _annotation_tools = [name for name, value in _annotation_settings["tools"].items() if value]
    if not _annotation_tools or set(_annotation_tools) - {"genomad", "phabox", "imgvr", "eggnog", "dramv"}:
        raise ValueError(
            "viral_annotation is enabled but selects no known tool: set "
            "modules.viral_annotation.parameters.tools.TOOL: true for one or more of "
            "genomad, phabox, imgvr, eggnog, dramv"
        )
    _annotation_envs = {
        "genomad": "genomad",
        "imgvr": "catalog",
        "eggnog": "eggnog",
        "dramv": "dramv",
    }
    _annotation_database_names = {
        "genomad": "genomad",
        "imgvr": "imgvr",
        "eggnog": "eggnog",
        "dramv": "dramv",
    }
    if "phabox" in _annotation_tools:
        _bind_phabox = getattr(CTX, "phabox_legacy_bindings", None)
        if _bind_phabox is None:
            raise ValueError("The legacy PhaBOX selection requires the phabox module directory")
        _legacy_phabox = _bind_phabox()
        _annotation_envs["phabox"] = _legacy_phabox["environment"]
        _annotation_database_names["phabox"] = _legacy_phabox["database"]
    _annotation_dbs = {tool: CTX.db(_annotation_database_names[tool]) for tool in _annotation_tools}
    for _tool in _annotation_tools:
        CTX.env(_annotation_envs[_tool])
    _annotation_catalog = CTX.catalog()
    _annotation_proteins = CTX.proteins() if "eggnog" in _annotation_tools else ""
    _dram_context = "dramv" in _annotation_tools and _annotation_settings["dramv_context"]
    if _dram_context:
        _context_db = CTX.db("virsorter2")

        rule annotation_viral_context:
            input:
                _annotation_catalog,
            output:
                fasta=CTX.work("dramv_context", "context.fna"),
                affi=CTX.work("dramv_context", "affi.tab"),
                status=CTX.work("dramv_context", "status.json"),
            log:
                CTX.log("viral_annotation", "shared", "dramv_context.log"),
            benchmark:
                CTX.log("viral_annotation", "shared", "dramv_context.benchmark.tsv")
            conda:
                CTX.env("virsorter2")
            threads: 16
            resources:
                mem_mb=128000,
                runtime=1440,
            params:
                script=str(CTX.repo / "modules/viral_annotation/scripts/context.py"),
                database=_context_db,
                out=CTX.work("dramv_context"),
                work=CTX.work("dramv_context", "native"),
                minimum=_annotation_settings["context_min_length_bp"],
            shell:
                "python {params.script:q} --input {input:q} --database {params.database:q} --output {params.out:q} "
                "--work {params.work:q} --log {log:q} --threads {threads} --min-length {params.minimum}"

    _other_annotation_tools = [tool for tool in _annotation_tools if tool != "genomad"]
    if _other_annotation_tools:

        rule viral_annotation_tool:
            input:
                catalog=_annotation_catalog,
                proteins=lambda wc: [_annotation_proteins] if wc.tool == "eggnog" else [],
                context=lambda wc: (
                    [
                        CTX.work("dramv_context", "context.fna"),
                        CTX.work("dramv_context", "affi.tab"),
                        CTX.work("dramv_context", "status.json"),
                    ]
                    if wc.tool == "dramv" and _dram_context
                    else []
                ),
            output:
                native=CTX.result("viral_annotation", "{tool}", "native.tsv"),
                evidence=CTX.result("viral_annotation", "{tool}", "evidence.tsv"),
                status=CTX.result("viral_annotation", "{tool}", "status.json"),
            log:
                CTX.log("viral_annotation", "shared", "{tool}.log"),
            benchmark:
                CTX.log("viral_annotation", "shared", "{tool}.benchmark.tsv")
            wildcard_constraints:
                tool="|".join(_other_annotation_tools),
            conda:
                lambda wc: CTX.env(_annotation_envs[wc.tool])
            threads: 8
            resources:
                mem_mb=96000,
                runtime=1440,
            params:
                script=str(CTX.repo / "modules/viral_annotation/scripts/run_tool.py"),
                database=lambda wc: _annotation_dbs[wc.tool],
                # The whole option or nothing: Snakemake renders an empty {x:q} as nothing, not ''.
                proteins=lambda wc: (
                    shlex.join(["--proteins", _annotation_proteins]) if wc.tool == "eggnog" else ""
                ),
                out=lambda wc: CTX.result("viral_annotation", wc.tool),
                work=lambda wc: CTX.work("viral_annotation", wc.tool),
                context=lambda wc: (
                    shlex.join(
                        [
                            "--context-fasta",
                            CTX.work("dramv_context", "context.fna"),
                            "--affi",
                            CTX.work("dramv_context", "affi.tab"),
                        ]
                    )
                    if wc.tool == "dramv" and _dram_context
                    else ""
                ),
                settings=json.dumps(_annotation_settings),
            shell:
                "python {params.script:q} --tool {wildcards.tool:q} --input {input.catalog:q} {params.proteins} "
                "--database {params.database:q} --output {params.out:q} --work {params.work:q} --log {log:q} "
                "--threads {threads} --settings {params.settings:q} {params.context}"

    if "genomad" in _annotation_tools:

        rule viral_annotation_genomad:
            input:
                catalog=_annotation_catalog,
            output:
                native=CTX.result("viral_annotation", "genomad", "native.tsv"),
                taxonomy=CTX.result("viral_annotation", "genomad", "taxonomy.tsv"),
                classification=CTX.result("viral_annotation", "genomad", "classification.tsv"),
                evidence=CTX.result("viral_annotation", "genomad", "evidence.tsv"),
                status=CTX.result("viral_annotation", "genomad", "status.json"),
            log:
                CTX.log("viral_annotation", "shared", "genomad.log"),
            benchmark:
                CTX.log("viral_annotation", "shared", "genomad.benchmark.tsv")
            conda:
                CTX.env("genomad")
            threads: 8
            resources:
                mem_mb=96000,
                runtime=1440,
            params:
                script=str(CTX.repo / "modules/viral_annotation/scripts/run_tool.py"),
                database=_annotation_dbs["genomad"],
                out=CTX.result("viral_annotation", "genomad"),
                work=CTX.work("viral_annotation", "genomad"),
                settings=json.dumps(_annotation_settings),
            shell:
                "python {params.script:q} --tool genomad --input {input.catalog:q} "
                "--database {params.database:q} --output {params.out:q} --work {params.work:q} "
                "--log {log:q} --threads {threads} --settings {params.settings:q}"

    _annotation_module = REPO / "modules/viral_annotation"

    rule publish_annotation_features:
        input:
            catalog=_annotation_catalog,
            native=lambda wc: CTX.annotation_projection_input(wc.tool),
            producer_status=lambda wc: CTX.annotation_projection_status(wc.tool),
            manifest=str(_annotation_module / "module.yaml"),
        output:
            table=CTX.result("viral_annotation", "{tool}", "features.tsv"),
            status=CTX.result("viral_annotation", "{tool}", "features.status.json"),
        log:
            CTX.log("viral_annotation", "shared", "{tool}.features.log"),
        benchmark:
            CTX.log("viral_annotation", "shared", "{tool}.features.benchmark.tsv")
        wildcard_constraints:
            tool="|".join(_annotation_tools),
        conda:
            CTX.env("core-python")
        params:
            script=str(_annotation_module / "scripts/publish.py"),
            options=lambda wc: CTX.annotation_projection_options(wc.tool),
        shell:
            "python {params.script:q} --tool {wildcards.tool:q} --catalog {input.catalog:q} "
            "--native {input.native:q} --manifest {input.manifest:q} --table {output.table:q} "
            "--status {output.status:q} {params.options} > {log:q} 2>&1"

    for _tool in _annotation_tools:
        CTX.targets.extend(
            [
                CTX.result("viral_annotation", _tool, "features.tsv"),
                CTX.result("viral_annotation", _tool, "features.status.json"),
            ]
        )
    CTX.targets.append(CTX.result("viral_annotation", "status.json"))

    rule summarize_viral_annotation:
        input:
            statuses=[CTX.result("viral_annotation", tool, "status.json") for tool in _annotation_tools],
            evidence=[CTX.result("viral_annotation", tool, "evidence.tsv") for tool in _annotation_tools],
            native=[CTX.result("viral_annotation", tool, "native.tsv") for tool in _annotation_tools],
        output:
            manifest=CTX.result("viral_annotation", "manifest.tsv"),
            evidence=CTX.result("viral_annotation", "evidence.tsv"),
            status=CTX.result("viral_annotation", "status.json"),
        log:
            CTX.log("viral_annotation", "shared", "summary.log"),
        benchmark:
            CTX.log("viral_annotation", "shared", "summary.benchmark.tsv")
        conda:
            CTX.env("core-python")
        params:
            script=str(CTX.repo / "modules/viral_annotation/scripts/summarize.py"),
            root=CTX.result("viral_annotation"),
            tools=_annotation_tools,
        shell:
            "python {params.script:q} --root {params.root:q} --selected {params.tools:q} > {log:q} 2>&1"
