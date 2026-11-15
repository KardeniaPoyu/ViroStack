"""Selected viral callers and optional CheckV quality processing."""

import json
import shlex

if CTX.enabled("viral_detection"):
    _call_settings = CTX.module("viral_detection")
    _call_tools = [name for name, enabled in _call_settings["tools"].items() if enabled]
    if not _call_tools or set(_call_tools) - {"vibrant", "virsorter2", "deepvirfinder"}:
        raise ValueError("viral_detection.tools must select known callers")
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

    if _dvf_upstream:

        rule prepare_dvf_script:
            input:
                upstream=_dvf_upstream,
            output:
                script=_dvf_script,
            log:
                CTX.log("viral_detection", "prepare_dvf.log"),
            localrule: True
            conda:
                CTX.env("core-python")
            params:
                script=CTX.script("catalogs/prepare_dvf.py"),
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
            script=CTX.script("catalogs/call_viruses.py"),
            work=lambda wc: CTX.work("viral_detection", wc.sample, wc.tool, "native"),
            database=lambda wc: _call_dbs[wc.tool],
            models=lambda wc: (
                _call_dbs[wc.tool]
                if wc.tool == "deepvirfinder"
                else _call_models if wc.tool == "vibrant" else ""
            ),
            source=lambda wc: _dvf_script if wc.tool == "deepvirfinder" else "",
            settings=json.dumps(_call_settings),
        shell:
            "python {params.script:q} --tool {wildcards.tool:q} --input {input.contigs:q} "
            "--database {params.database:q} --models {params.models:q} --script {params.source:q} "
            "--output {output.candidates:q} --status {output.status:q} --work {params.work:q} "
            "--log {log:q} --threads {threads} --settings {params.settings:q}"

    rule merge_viral_candidates:
        input:
            calls=lambda wc: [
                CTX.work("viral_detection", wc.sample, t, "candidates.tsv") for t in _call_tools
            ],
            statuses=lambda wc: [
                CTX.work("viral_detection", wc.sample, t, "status.json") for t in _call_tools
            ],
            assembly=lambda wc: [CTX.contigs(wc.sample)] if "deepvirfinder" in _call_tools else [],
        output:
            fasta=CTX.result("viral_detection", "{sample}", "candidates.fna"),
            provenance=CTX.result("viral_detection", "{sample}", "sources.tsv"),
            status=CTX.result("viral_detection", "{sample}", "status.json"),
        log:
            CTX.log("viral_detection", "{sample}", "merge.log"),
        conda:
            CTX.env("core-python")
        params:
            script=CTX.script("catalogs/merge_candidates.py"),
            callers=lambda wc: caller_merge_args(wc.sample, _call_tools),
            minimum=_call_settings["deepvirfinder_min_length_bp"],
            score=_call_settings["deepvirfinder_score"],
            pvalue=_call_settings["deepvirfinder_pvalue"],
        shell:
            "python {params.script:q} {params.callers} --output-fasta {output.fasta:q} "
            "--provenance {output.provenance:q} --status {output.status:q} "
            "--min-length {params.minimum} --min-score {params.score} --max-pvalue {params.pvalue} > {log:q} 2>&1"


if CTX.enabled("viral_quality"):
    _quality_db = CTX.db("checkv")
    CTX.targets.extend(CTX.result("viral_quality", s, "status.json") for s in CTX.samples)

    rule assess_viral_quality:
        input:
            fasta=lambda wc: CTX.candidates(wc.sample),
            provenance=lambda wc: (
                [CTX.result("viral_detection", wc.sample, "sources.tsv")]
                if CTX.enabled("viral_detection")
                else []
            ),
        output:
            community=CTX.result("viral_quality", "{sample}", "community.fna"),
            genome=CTX.result("viral_quality", "{sample}", "genome_quality.fna"),
            uncertain=CTX.result("viral_quality", "{sample}", "uncertain.fna"),
            quality=CTX.result("viral_quality", "{sample}", "quality_summary.tsv"),
            decisions=CTX.result("viral_quality", "{sample}", "decisions.tsv"),
            viruses=CTX.result("viral_quality", "{sample}", "viruses.fna"),
            proviruses=CTX.result("viral_quality", "{sample}", "proviruses.fna"),
            status=CTX.result("viral_quality", "{sample}", "status.json"),
        log:
            CTX.log("viral_quality", "{sample}", "checkv.log"),
        conda:
            CTX.env("checkv")
        threads: 8
        resources:
            mem_mb=32000,
            runtime=720,
            sample_slots=1,
        params:
            script=CTX.script("catalogs/quality.py"),
            database=_quality_db,
            source=lambda wc: (
                shlex.join(["--provenance", CTX.result("viral_detection", wc.sample, "sources.tsv")])
                if CTX.enabled("viral_detection")
                else ""
            ),
            out=lambda wc: CTX.result("viral_quality", wc.sample),
            work=lambda wc: CTX.work("viral_quality", wc.sample),
            settings=json.dumps(CTX.module("viral_quality")),
        shell:
            "python {params.script:q} --input {input.fasta:q} {params.source} --database {params.database:q} "
            "--output {params.out:q} --work {params.work:q} --log {log:q} --threads {threads} --settings {params.settings:q}"
