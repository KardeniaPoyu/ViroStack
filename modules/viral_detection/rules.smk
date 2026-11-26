"""Selected viral callers and optional CheckV quality processing."""

import json
import shlex

if CTX.enabled("viral_detection"):
    _call_settings = CTX.module("viral_detection")
    _call_tools = [name for name, enabled in _call_settings["tools"].items() if enabled]
    _genomad_receipt, _genomad_calls = CTX.genomad_candidate_imports()
    if set(_call_tools) - {"vibrant", "virsorter2", "deepvirfinder"} or not (_call_tools or _genomad_receipt):
        raise ValueError(
            "viral_detection requires at least one known native caller or a geNomad candidate import"
        )
    _call_envs = {"vibrant": "vibrant", "virsorter2": "virsorter2", "deepvirfinder": "dvf"}
    _call_dbs = {tool: CTX.db("dvf_models" if tool == "deepvirfinder" else tool) for tool in _call_tools}
    _call_models = CTX.db("vibrant_models") if "vibrant" in _call_tools else ""
    # DeepVirFinder: a user-supplied script runs as given. Otherwise the pinned upstream dvf.py, which
    # is not redistributed with the workflow, is taken from the user's copy of the protocol (next to
    # the registered models unless deepvirfinder_upstream names it), checked and patched by
    # prepare_dvf_script into the run.
    _dvf_upstream = ""
    if "deepvirfinder" not in _call_tools:
        _dvf_script = ""
    elif _call_settings["deepvirfinder_script"]:
        _dvf_script = CTX.data_path(_call_settings["deepvirfinder_script"])
    else:
        _dvf_upstream = CTX.data_path(
            _call_settings["deepvirfinder_upstream"]
            or str(Path(_call_dbs["deepvirfinder"]).parent / "dvf.py")
        )
        _dvf_script = CTX.work("viral_detection", "deepvirfinder", "dvf.py")
    for _tool in _call_tools:
        CTX.env(_call_envs[_tool])
    CTX.targets.extend(CTX.result("viral_detection", s, "status.json") for s in CTX.samples)
    CTX.targets.append(CTX.result("viral_detection", "products", "sample_features.status.json"))
    CTX.targets.extend(
        CTX.result("viral_detection", "products", name)
        for name in ("sequence_identity.tsv", "identity_status.json")
    )

    if _dvf_upstream:

        rule prepare_dvf_script:
            input:
                upstream=_dvf_upstream,
            output:
                script=_dvf_script,
            log:
                CTX.log("viral_detection", "prepare_dvf.log"),
            benchmark:
                CTX.log("viral_detection", "prepare_dvf.benchmark.tsv")
            localrule: True
            conda:
                CTX.env("core-python")
            params:
                script=str(CTX.repo / "modules/viral_detection/scripts/prepare_dvf.py"),
                patch=CTX.script("vendor/deepvirfinder/viro-stack.patch"),
                checksums=CTX.script("vendor/deepvirfinder/dvf.sha256"),
            shell:
                "python {params.script:q} --upstream {input.upstream:q} --patch {params.patch:q} "
                "--checksums {params.checksums:q} --output {output.script:q} > {log:q} 2>&1"

    rule viral_caller:
        input:
            contigs=lambda wc: CTX.contigs(wc.sample),
            asset=lambda wc: [_dvf_script] if wc.tool == "deepvirfinder" else [],
        output:
            candidates=CTX.work("viral_detection", "{sample}", "{tool}", "candidates.tsv"),
            status=CTX.work("viral_detection", "{sample}", "{tool}", "status.json"),
        log:
            CTX.log("viral_detection", "{sample}", "{tool}.log"),
        benchmark:
            CTX.log("viral_detection", "{sample}", "{tool}.benchmark.tsv")
        wildcard_constraints:
            tool="|".join(_call_tools),
        conda:
            lambda wc: CTX.env(_call_envs[wc.tool])
        threads: 16
        resources:
            mem_mb=128000,
            runtime=1440,
            sample_slots=1,
        params:
            script=str(CTX.repo / "modules/viral_detection/scripts/call_viruses.py"),
            work=lambda wc: CTX.work("viral_detection", wc.sample, wc.tool, "native"),
            database=lambda wc: _call_dbs[wc.tool],
            # Whole options or nothing: Snakemake renders an empty {x:q} as nothing, not ''.
            models=lambda wc: (
                shlex.join(["--models", _call_dbs[wc.tool]])
                if wc.tool == "deepvirfinder"
                else shlex.join(["--models", _call_models]) if wc.tool == "vibrant" else ""
            ),
            source=lambda wc: shlex.join(["--script", _dvf_script]) if wc.tool == "deepvirfinder" else "",
            settings=json.dumps(_call_settings),
        shell:
            "python {params.script:q} --tool {wildcards.tool:q} --input {input.contigs:q} "
            "--database {params.database:q} {params.models} {params.source} "
            "--output {output.candidates:q} --status {output.status:q} --work {params.work:q} "
            "--log {log:q} --threads {threads} --settings {params.settings:q}"

    rule merge_viral_candidates:
        input:
            calls=lambda wc: [
                CTX.work("viral_detection", wc.sample, t, "candidates.tsv") for t in _call_tools
            ],
            imported=lambda wc: [_genomad_receipt, _genomad_calls[wc.sample]] if _genomad_receipt else [],
            statuses=lambda wc: [
                CTX.work("viral_detection", wc.sample, t, "status.json") for t in _call_tools
            ],
            assembly=lambda wc: CTX.contigs(wc.sample),
        output:
            fasta=CTX.result("viral_detection", "{sample}", "candidates.fna"),
            provenance=CTX.result("viral_detection", "{sample}", "sources.tsv"),
            status=CTX.result("viral_detection", "{sample}", "status.json"),
        log:
            CTX.log("viral_detection", "{sample}", "merge.log"),
        benchmark:
            CTX.log("viral_detection", "{sample}", "merge.benchmark.tsv")
        conda:
            CTX.env("core-python")
        params:
            script=str(CTX.repo / "modules/viral_detection/scripts/merge_candidates.py"),
            callers=lambda wc: CTX.caller_merge_args(wc.sample, _call_tools, _genomad_receipt, _genomad_calls),
            minimum=_call_settings["deepvirfinder_min_length_bp"],
            score=_call_settings["deepvirfinder_score"],
            pvalue=_call_settings["deepvirfinder_pvalue"],
        shell:
            "python {params.script:q} {params.callers} --assembly {input.assembly:q} "
            "--output-fasta {output.fasta:q} --provenance {output.provenance:q} --status {output.status:q} "
            "--min-length {params.minimum} --min-score {params.score} --max-pvalue {params.pvalue} > {log:q} 2>&1"

    rule publish_candidate_identities:
        input:
            sources=[CTX.result("viral_detection", s, "sources.tsv") for s in CTX.samples],
            statuses=[CTX.result("viral_detection", s, "status.json") for s in CTX.samples],
        output:
            table=CTX.result("viral_detection", "products", "sequence_identity.tsv"),
            status=CTX.result("viral_detection", "products", "identity_status.json"),
        log:
            CTX.log("viral_detection", "shared", "identity_product.log"),
        benchmark:
            CTX.log("viral_detection", "shared", "identity_product.benchmark.tsv")
        conda:
            CTX.env("core-python")
        params:
            script=str(REPO / "modules/viral_detection/scripts/publish_identity.py"),
            samples=json.dumps(CTX.samples),
        shell:
            "python {params.script:q} --samples {params.samples:q} --sources {input.sources:q} "
            "--statuses {input.statuses:q} --table {output.table:q} --status {output.status:q} > {log:q} 2>&1"

    rule publish_candidate_support_sample_features:
        input:
            tables=[CTX.result("viral_detection", s, "sources.tsv") for s in CTX.samples],
            statuses=[CTX.result("viral_detection", s, "status.json") for s in CTX.samples],
        output:
            table=CTX.result("viral_detection", "products", "sample_features.tsv"),
            status=CTX.result("viral_detection", "products", "sample_features.status.json"),
        log:
            CTX.log("viral_detection", "shared", "sample_features.log"),
        benchmark:
            CTX.log("viral_detection", "shared", "sample_features.benchmark.tsv")
        conda:
            CTX.env("core-python")
        threads: 1
        resources:
            mem_mb=4000,
            runtime=5,
        params:
            script=str(CTX.repo / "modules/viral_detection/scripts/project_sample_features.py"),
            samples=json.dumps(CTX.samples),
            outdir=CTX.result("viral_detection", "products"),
        shell:
            "python {params.script:q} --samples {params.samples:q} --tables {input.tables:q} "
            "--statuses {input.statuses:q} --outdir {params.outdir:q} > {log:q} 2>&1"
