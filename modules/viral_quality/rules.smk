"""Selected viral callers and optional CheckV quality processing."""

import json
import shlex

if CTX.enabled("viral_quality"):
    # inputs.viral_candidates names no sample: not one sample's candidates (CFG015, audit V50).
    CTX.per_sample_candidates("viral_quality")
    _quality_db = CTX.db("checkv")
    _quality_settings = CTX.module("viral_quality")
    _quality_settings.pop("use_imported_candidate_support")
    _min_exact_callers = _quality_settings["community_min_exact_callers"]
    if _min_exact_callers < 0:
        raise ValueError("viral_quality.community_min_exact_callers requires a nonnegative integer")
    _quality_sources = {sample: CTX.candidate_provenance(sample) for sample in CTX.samples}
    _quality_source_flag = "--provenance" if CTX.enabled("viral_detection") else "--imported-provenance"
    CTX.targets.extend(CTX.result("viral_quality", s, "status.json") for s in CTX.samples)
    CTX.targets.append(CTX.result("viral_quality", "products", "sample_features.status.json"))

    rule assess_viral_quality:
        input:
            fasta=lambda wc: CTX.candidates(wc.sample),
            provenance=lambda wc: [_quality_sources[wc.sample]] if _quality_sources[wc.sample] else [],
        output:
            community=CTX.result("viral_quality", "{sample}", "community.fna"),
            genome=CTX.result("viral_quality", "{sample}", "genome_quality.fna"),
            uncertain=CTX.result("viral_quality", "{sample}", "uncertain.fna"),
            quality=CTX.result("viral_quality", "{sample}", "quality_summary.tsv"),
            region_quality=CTX.result("viral_quality", "{sample}", "region_quality_summary.tsv"),
            decisions=CTX.result("viral_quality", "{sample}", "decisions.tsv"),
            viruses=CTX.result("viral_quality", "{sample}", "viruses.fna"),
            proviruses=CTX.result("viral_quality", "{sample}", "proviruses.fna"),
            status=CTX.result("viral_quality", "{sample}", "status.json"),
        log:
            CTX.log("viral_quality", "{sample}", "checkv.log"),
        benchmark:
            CTX.log("viral_quality", "{sample}", "checkv.benchmark.tsv")
        conda:
            CTX.env("checkv")
        threads: 8
        resources:
            mem_mb=32000,
            runtime=720,
            sample_slots=1,
        params:
            script=str(CTX.repo / "modules/viral_quality/scripts/quality.py"),
            database=_quality_db,
            source=lambda wc: (
                shlex.join([_quality_source_flag, _quality_sources[wc.sample]])
                if _quality_sources[wc.sample]
                else ""
            ),
            out=lambda wc: CTX.result("viral_quality", wc.sample),
            work=lambda wc: CTX.work("viral_quality", wc.sample),
            settings=json.dumps(_quality_settings),
        shell:
            "python {params.script:q} --input {input.fasta:q} {params.source} --database {params.database:q} "
            "--output {params.out:q} --work {params.work:q} --log {log:q} --threads {threads} --settings {params.settings:q}"

    rule publish_quality_sample_features:
        input:
            tables=[CTX.result("viral_quality", s, "decisions.tsv") for s in CTX.samples],
            statuses=[CTX.result("viral_quality", s, "status.json") for s in CTX.samples],
        output:
            table=CTX.result("viral_quality", "products", "sample_features.tsv"),
            status=CTX.result("viral_quality", "products", "sample_features.status.json"),
        log:
            CTX.log("viral_quality", "shared", "sample_features.log"),
        benchmark:
            CTX.log("viral_quality", "shared", "sample_features.benchmark.tsv")
        conda:
            CTX.env("core-python")
        threads: 1
        resources:
            mem_mb=4000,
            runtime=5,
        params:
            script=str(CTX.repo / "modules/viral_quality/scripts/project_sample_features.py"),
            samples=json.dumps(CTX.samples),
            outdir=CTX.result("viral_quality", "products"),
        shell:
            "python {params.script:q} --samples {params.samples:q} --tables {input.tables:q} "
            "--statuses {input.statuses:q} --outdir {params.outdir:q} > {log:q} 2>&1"
