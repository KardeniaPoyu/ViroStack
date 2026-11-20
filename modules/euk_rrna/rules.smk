"""Barrnap fungal-kingdom rRNA and optional SILVA 18S similarity with a per-sequence LCA."""

import re

if CTX.enabled("euk_rrna"):
    EUK_SETTINGS = CTX.module("euk_rrna")
    EUK_ROOT = CTX.result("euk_rrna")
    EUK_CONTIGS = {sample: CTX.contigs(sample) for sample in CTX.samples}

    rule euk_rrna_extract:
        input:
            contigs=lambda wc: EUK_CONTIGS[wc.sample],
        output:
            fasta=CTX.result("euk_rrna", "{sample}.euk_rrna.fa"),
            gff=CTX.result("euk_rrna", "{sample}.euk_rrna.gff"),
        log:
            CTX.log("euk_rrna", "{sample}", "barrnap.log"),
        benchmark:
            CTX.log("euk_rrna", "{sample}", "barrnap.benchmark.tsv")
        wildcard_constraints:
            sample="|".join(re.escape(sample) for sample in CTX.samples),
        conda:
            CTX.env("barrnap")
        threads: 1
        resources:
            mem_mb=8000,
            runtime=240,
            sample_slots=1,
        params:
            check=str(CTX.repo / "modules/euk_rrna/scripts/barrnap_check.py"),
        shell:
            r"""
            barrnap --kingdom fun --threads {threads} --quiet --outseq {output.fasta:q} {input.contigs:q} \
              > {output.gff:q} 2> {log:q}
            test -s {output.gff:q}
            python {params.check:q} --gff {output.gff:q} --fasta {output.fasta:q} 2>> {log:q} \
              || {{ cat {log:q} >&2; exit 1; }}
            """

    CTX.targets.extend(expand(CTX.result("euk_rrna", "{sample}.euk_rrna.fa"), sample=CTX.samples))
    CTX.targets.extend(expand(CTX.result("euk_rrna", "{sample}.euk_rrna.gff"), sample=CTX.samples))
    if EUK_SETTINGS["classify"]:
        EUK_SILVA = CTX.db("silva_ssu")
        EUK_CHUNKS = CTX.euk_chunk_ids(EUK_SETTINGS["silva_chunks"])
        EUK_LCA_FRACTION, EUK_LCA_COVERAGE = CTX.euk_lca_settings(EUK_SETTINGS)
        EUK_SCRIPT = str(CTX.repo / "modules/euk_rrna/scripts/silva.py")
        # blastn's target cap; the LCA step reads it to flag kept sets the cap may have cut.
        EUK_SILVA_MAX_TARGETS = 10
        EUK_QUERY_CHUNKS = expand(
            CTX.work("euk_rrna", "silva_chunks", "query_{chunk}.fa"), chunk=EUK_CHUNKS
        )
        EUK_HIT_CHUNKS = expand(
            CTX.work("euk_rrna", "silva_chunks", "hits_{chunk}.tsv"), chunk=EUK_CHUNKS
        )

        rule euk_rrna_silva_query:
            input:
                fasta=expand(CTX.result("euk_rrna", "{sample}.euk_rrna.fa"), sample=CTX.samples),
                gff=expand(CTX.result("euk_rrna", "{sample}.euk_rrna.gff"), sample=CTX.samples),
            output:
                query=CTX.result("euk_rrna", "euk18S_all.fa"),
            log:
                CTX.log("euk_rrna", "shared", "silva_query.log"),
            benchmark:
                CTX.log("euk_rrna", "shared", "silva_query.benchmark.tsv")
            conda:
                CTX.env("seqkit-blast")
            threads: 1
            resources:
                mem_mb=4000,
                runtime=60,
                sample_slots=1,
            params:
                root=EUK_ROOT,
                samples=CTX.samples,
            shell:
                r"""
                ROOT={params.root:q}
                W=$(mktemp -d "$ROOT/.silva.XXXXXX"); export TMPDIR="$W"; trap 'rm -rf -- "$W"' EXIT
                : > {output.query:q}; n_ids=0
                for s in {params.samples:q}; do
                  awk -F'\t' '!/^#/ && $9 ~ /Name=18S_rRNA/ {{print $1":"($4-1)"-"$5"("$7")"}}' \
                    "$ROOT/$s.euk_rrna.gff" | sort -u > "$W/$s.ids"
                  n_ids=$((n_ids + $(wc -l < "$W/$s.ids")))
                  seqkit grep -n -f "$W/$s.ids" "$ROOT/$s.euk_rrna.fa" | seqkit rmdup -n 2>/dev/null \
                    | sed "s/^>/>$s|/" >> {output.query:q}
                done
                n_seq=$(grep -c '>' {output.query:q} || true)
                [ "$n_ids" -eq "$n_seq" ] || {{
                  echo "18S identifiers $n_ids differ from extracted sequences $n_seq" >&2; exit 1
                }}
                """

        rule euk_rrna_silva_database:
            input:
                silva=EUK_SILVA,
            output:
                database=directory(CTX.work("euk_rrna", "silva_db")),
                taxonomy=CTX.result("euk_rrna", "silva_tax.tsv.gz"),
            log:
                CTX.log("euk_rrna", "shared", "silva_database.log"),
            benchmark:
                CTX.log("euk_rrna", "shared", "silva_database.benchmark.tsv")
            conda:
                CTX.env("seqkit-blast")
            threads: 1
            resources:
                mem_mb=16000,
                runtime=120,
                sample_slots=1,
            shell:
                r"""
                test -s {input.silva:q}
                mkdir -p {output.database:q}
                W=$(mktemp -d {output.database:q}/.build.XXXXXX); trap 'rm -rf -- "$W"' EXIT
                gzip -dc {input.silva:q} | seqkit seq -w 0 | awk -v tax="$W/silva_tax.tsv" '
                  /^>/ {{
                    n++; h=substr($0,2); sp=index(h," ")
                    print "s" n "\t" substr(h,1,sp-1) "\t" substr(h,sp+1) > tax
                    print ">s" n; next
                  }}
                  {{ s=toupper($0); gsub(/U/,"T",s); print s }}' > "$W/silva_dna.fa"
                makeblastdb -in "$W/silva_dna.fa" -dbtype nucl -out {output.database:q}/silva_db \
                  > {log:q} 2>&1
                gzip -c "$W/silva_tax.tsv" > {output.taxonomy:q}
                """

        rule euk_rrna_silva_split:
            input:
                query=rules.euk_rrna_silva_query.output.query,
            output:
                chunks=EUK_QUERY_CHUNKS,
            log:
                CTX.log("euk_rrna", "shared", "silva_split.log"),
            benchmark:
                CTX.log("euk_rrna", "shared", "silva_split.benchmark.tsv")
            conda:
                CTX.env("seqkit-blast")
            threads: 1
            resources:
                mem_mb=2000,
                runtime=30,
                sample_slots=1,
            params:
                script=EUK_SCRIPT,
            shell:
                "python {params.script:q} split --query {input.query:q} "
                "--chunks {output.chunks:q} > {log:q} 2>&1"

        rule euk_rrna_silva_chunk:
            input:
                query=CTX.work("euk_rrna", "silva_chunks", "query_{chunk}.fa"),
                database=rules.euk_rrna_silva_database.output.database,
            output:
                hits=CTX.work("euk_rrna", "silva_chunks", "hits_{chunk}.tsv"),
            log:
                CTX.log("euk_rrna", "chunks", "{chunk}.log"),
            benchmark:
                CTX.log("euk_rrna", "chunks", "{chunk}.benchmark.tsv")
            wildcard_constraints:
                chunk="|".join(EUK_CHUNKS),
            conda:
                CTX.env("seqkit-blast")
            threads: 1
            resources:
                mem_mb=6000,
                runtime=360,
            params:
                max_targets=EUK_SILVA_MAX_TARGETS,
            shell:
                r"""
                if [ -s {input.query:q} ]; then
                  blastn -task megablast -query {input.query:q} -db {input.database:q}/silva_db \
                    -evalue 1e-20 -max_target_seqs {params.max_targets} -num_threads 1 \
                    -outfmt "6 qseqid stitle pident length qlen slen evalue bitscore qstart qend" \
                    > {output.hits:q}.tmp 2> {log:q}
                else
                  : > {output.hits:q}.tmp; echo 'empty query chunk' > {log:q}
                fi
                mv {output.hits:q}.tmp {output.hits:q}
                """

        rule euk_rrna_silva_merge:
            input:
                hits=EUK_HIT_CHUNKS,
            output:
                hits=CTX.result("euk_rrna", "euk18S_vs_silva.tsv"),
            log:
                CTX.log("euk_rrna", "shared", "silva_merge.log"),
            benchmark:
                CTX.log("euk_rrna", "shared", "silva_merge.benchmark.tsv")
            conda:
                CTX.env("seqkit-blast")
            threads: 1
            resources:
                mem_mb=2000,
                runtime=30,
                sample_slots=1,
            params:
                script=EUK_SCRIPT,
            shell:
                "python {params.script:q} merge --hits {input.hits:q} --output {output.hits:q} > {log:q} 2>&1"

        rule euk_rrna_silva_lca:
            input:
                query=rules.euk_rrna_silva_query.output.query,
                hits=rules.euk_rrna_silva_merge.output.hits,
                taxonomy=rules.euk_rrna_silva_database.output.taxonomy,
            output:
                lca=CTX.result("euk_rrna", "euk18S_lca.tsv"),
            log:
                CTX.log("euk_rrna", "shared", "silva_lca.log"),
            benchmark:
                CTX.log("euk_rrna", "shared", "silva_lca.benchmark.tsv")
            conda:
                CTX.env("seqkit-blast")
            threads: 1
            resources:
                mem_mb=4000,
                runtime=30,
                sample_slots=1,
            params:
                script=EUK_SCRIPT,
                fraction=EUK_LCA_FRACTION,
                coverage=EUK_LCA_COVERAGE,
                max_targets=EUK_SILVA_MAX_TARGETS,
            shell:
                "python {params.script:q} lca --query {input.query:q} --hits {input.hits:q} "
                "--taxonomy {input.taxonomy:q} --bitscore-fraction {params.fraction} "
                "--min-query-coverage {params.coverage} --max-target-seqs {params.max_targets} "
                "--output {output.lca:q} > {log:q} 2>&1"

        CTX.targets.extend(
            [
                rules.euk_rrna_silva_query.output.query,
                rules.euk_rrna_silva_merge.output.hits,
                rules.euk_rrna_silva_database.output.taxonomy,
                rules.euk_rrna_silva_lca.output.lca,
            ]
        )
