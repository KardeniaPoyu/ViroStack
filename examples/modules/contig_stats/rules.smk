"""Example module added as a directory: contig length summary per sample."""

if CTX.enabled("contig_stats"):
    _contig_stats = CTX.module("contig_stats")
    CTX.targets.extend(CTX.result("contig_stats", s, "lengths.tsv") for s in CTX.samples)

    rule contig_stats:
        input:
            contigs=lambda wc: CTX.input_product("sample_assembly", wc.sample),
        output:
            table=ensure(CTX.result("contig_stats", "{sample}", "lengths.tsv"), non_empty=True),
        log:
            CTX.log("contig_stats", "{sample}.log"),
        benchmark:
            CTX.log("contig_stats", "{sample}.benchmark.tsv")
        conda:
            CTX.env("core-python")
        params:
            script=str(REPO / "modules/contig_stats/scripts/lengths.py"),
            min_length=_contig_stats["min_length_bp"],
        shell:
            "python {params.script:q} --contigs {input.contigs:q} --min-length {params.min_length} "
            "--output {output.table:q} > {log:q} 2>&1"
