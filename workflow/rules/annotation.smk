"""Selected annotation tools have independent dependencies and native evidence."""

import json
import shlex

if CTX.enabled("viral_annotation"):
    _annotation_settings = CTX.module("viral_annotation")
    _annotation_tools = [name for name, value in _annotation_settings["tools"].items() if value]
    if not _annotation_tools or set(_annotation_tools) - {"genomad", "phabox", "imgvr", "eggnog", "dramv"}:
        raise ValueError("viral_annotation.tools must select known annotation tools")
    _annotation_envs = {
        "genomad": "genomad",
        "phabox": "phabox",
        "imgvr": "catalog",
        "eggnog": "eggnog",
        "dramv": "dramv",
    }
    _annotation_dbs = {tool: CTX.db(tool) for tool in _annotation_tools}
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
            conda:
                CTX.env("virsorter2")
            threads: 16
            resources:
                mem_mb=128000,
                runtime=1440,
            params:
                script=CTX.script("annotation/context.py"),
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
            wildcard_constraints:
                tool="|".join(_other_annotation_tools),
            conda:
                lambda wc: CTX.env(_annotation_envs[wc.tool])
            threads: 8
            resources:
                mem_mb=96000,
                runtime=1440,
            params:
                script=CTX.script("annotation/run_tool.py"),
                database=lambda wc: _annotation_dbs[wc.tool],
                proteins=lambda wc: _annotation_proteins if wc.tool == "eggnog" else "",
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
                "python {params.script:q} --tool {wildcards.tool:q} --input {input.catalog:q} --proteins {params.proteins:q} "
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
            conda:
                CTX.env("genomad")
            threads: 8
            resources:
                mem_mb=96000,
                runtime=1440,
            params:
                script=CTX.script("annotation/run_tool.py"),
                database=_annotation_dbs["genomad"],
                out=CTX.result("viral_annotation", "genomad"),
                work=CTX.work("viral_annotation", "genomad"),
                settings=json.dumps(_annotation_settings),
            shell:
                "python {params.script:q} --tool genomad --input {input.catalog:q} "
                "--database {params.database:q} --output {params.out:q} --work {params.work:q} "
                "--log {log:q} --threads {threads} --settings {params.settings:q}"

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
        conda:
            CTX.env("core-python")
        params:
            script=CTX.script("annotation/summarize.py"),
            root=CTX.result("viral_annotation"),
            tools=_annotation_tools,
        shell:
            "python {params.script:q} --root {params.root:q} --selected {params.tools:q} > {log:q} 2>&1"


# DRAM 1.4.6 cannot set the A and T auxiliary flags; every DRAM-v consumer reads
# the corrected table from CTX.dramv_annotations(), never the native one.
DRAMV_NATIVE = CTX.dramv_native()
if DRAMV_NATIVE is not None:
    DRAMV_ANNOTATIONS = CTX.dramv_annotations()
    DRAMV_AUDIT = str(Path(DRAMV_ANNOTATIONS).parent / "flag_correction")

    rule dramv_flag_correction:
        input:
            native=DRAMV_NATIVE,
        output:
            annotations=DRAMV_ANNOTATIONS,
            delta=f"{DRAMV_AUDIT}/flag_delta.tsv",
            gained=f"{DRAMV_AUDIT}/gained_genes.tsv",
            status=f"{DRAMV_AUDIT}/status.json",
        log:
            CTX.log("dramv_flag_correction", "flag_correction.log"),
        conda:
            CTX.env("dramv")
        threads: 1
        resources:
            mem_mb=4000,
            runtime=60,
        params:
            script=CTX.script("annotation/dramv_flags.py"),
            audit=DRAMV_AUDIT,
        shell:
            "python {params.script:q} --native {input.native:q} --output {output.annotations:q} "
            "--audit {params.audit:q} > {log:q} 2>&1"

    if DRAMV_NATIVE == CTX.result("viral_annotation", "dramv", "native.tsv"):
        CTX.targets.extend(list(rules.dramv_flag_correction.output))
