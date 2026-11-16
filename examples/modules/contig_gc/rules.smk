"""Example module with a step that may run in chunks: per-contig length and GC fraction."""

if CTX.enabled("contig_gc"):
    CONTIG_GC_SCRIPT = str(REPO / "modules/contig_gc/scripts/gc.py")
    CONTIG_GC_CHUNKS = CTX.chunk_count("contig_gc", "table")
    CTX.targets.extend(CTX.result("contig_gc", s, "gc.tsv") for s in CTX.samples)

    if CONTIG_GC_CHUNKS == 1:

        # The unsplit rule: with the default of 1 chunk the plan is exactly this one job per sample.
        rule contig_gc:
            input:
                contigs=lambda wc: CTX.contigs(wc.sample),
            output:
                table=ensure(CTX.result("contig_gc", "{sample}", "gc.tsv"), non_empty=True),
            log:
                CTX.log("contig_gc", "{sample}.log"),
            benchmark:
                CTX.log("contig_gc", "{sample}.benchmark.tsv")
            conda:
                CTX.env("core-python")
            params:
                script=CONTIG_GC_SCRIPT,
            shell:
                "python {params.script:q} --contigs {input.contigs:q} --output {output.table:q} > {log:q} 2>&1"

    else:

        # Snakemake's scatter-gather; other wildcards are escaped ({{sample}}) so only the chunks expand.
        scattergather:
            contig_gc_table=CONTIG_GC_CHUNKS,

        rule contig_gc_split:
            input:
                contigs=lambda wc: CTX.contigs(wc.sample),
            output:
                ensure(
                    scatter.contig_gc_table(
                        CTX.work("contig_gc", "{{sample}}", "pieces", "{scatteritem}.fna")
                    )
                ),
            log:
                CTX.log("contig_gc", "{sample}.split.log"),
            benchmark:
                CTX.log("contig_gc", "{sample}.split.benchmark.tsv")
            conda:
                CTX.env("core-python")
            params:
                chunks=CTX.script("lib/chunks.py"),
            shell:
                "python {params.chunks:q} split-fasta --input {input.contigs:q} --outputs {output:q} > {log:q} 2>&1"

        rule contig_gc_piece:
            input:
                CTX.work("contig_gc", "{sample}", "pieces", "{scatteritem}.fna"),
            output:
                ensure(CTX.work("contig_gc", "{sample}", "pieces", "{scatteritem}.tsv"), non_empty=True),
            log:
                CTX.log("contig_gc", "{sample}.{scatteritem}.log"),
            benchmark:
                CTX.log("contig_gc", "{sample}.{scatteritem}.benchmark.tsv")
            conda:
                CTX.env("core-python")
            params:
                script=CONTIG_GC_SCRIPT,
            shell:
                "python {params.script:q} --contigs {input:q} --output {output:q} > {log:q} 2>&1"

        rule contig_gc_merge:
            input:
                gather.contig_gc_table(CTX.work("contig_gc", "{{sample}}", "pieces", "{scatteritem}.tsv")),
            output:
                table=ensure(CTX.result("contig_gc", "{sample}", "gc.tsv"), non_empty=True),
            log:
                CTX.log("contig_gc", "{sample}.merge.log"),
            benchmark:
                CTX.log("contig_gc", "{sample}.merge.benchmark.tsv")
            conda:
                CTX.env("core-python")
            params:
                chunks=CTX.script("lib/chunks.py"),
            shell:
                "python {params.chunks:q} merge-tables --inputs {input:q} --output {output.table:q} > {log:q} 2>&1"
