"""Barrnap fungal-kingdom rRNA and optional SILVA 18S similarity search."""
import re

if CTX.enabled('euk_rrna'):
    EUK_SETTINGS = CTX.module('euk_rrna')
    EUK_ROOT = CTX.result('euk_rrna')
    EUK_CONTIGS = {sample: CTX.contigs(sample) for sample in CTX.samples}
    rule euk_rrna_extract:
        input: contigs=lambda wc: EUK_CONTIGS[wc.sample]
        output: fasta=CTX.result('euk_rrna','{sample}.euk_rrna.fa'), gff=CTX.result('euk_rrna','{sample}.euk_rrna.gff')
        wildcard_constraints: sample='|'.join(re.escape(sample) for sample in CTX.samples)
        threads: 1
        resources: mem_mb=8000, runtime=240, sample_slots=1
        conda: CTX.env('barrnap')
        log: CTX.log('euk_rrna','{sample}','barrnap.log')
        shell:
            r"""
            barrnap --kingdom fun --threads {threads} --quiet --outseq {output.fasta:q} {input.contigs:q} > {output.gff:q} 2> {log:q}
            test -s {output.gff:q}
            if [ ! -f {output.fasta:q} ]; then
              if awk -F'\t' '!/^#/ && NF>=9 {{found=1}} END {{exit !found}}' {output.gff:q}; then
                echo 'barrnap reported features but did not create FASTA' >> {log:q}; exit 1
              fi
              : > {output.fasta:q}
            fi
            """
    CTX.targets.extend(expand(CTX.result('euk_rrna','{sample}.euk_rrna.fa'), sample=CTX.samples))
    CTX.targets.extend(expand(CTX.result('euk_rrna','{sample}.euk_rrna.gff'), sample=CTX.samples))

    if EUK_SETTINGS['classify']:
        EUK_SILVA = CTX.db('silva_ssu')
        rule euk_rrna_silva_similarity:
            input:
                fasta=expand(CTX.result('euk_rrna','{sample}.euk_rrna.fa'), sample=CTX.samples),
                gff=expand(CTX.result('euk_rrna','{sample}.euk_rrna.gff'), sample=CTX.samples),
                silva=EUK_SILVA
            output:
                query=CTX.result('euk_rrna','euk18S_all.fa'),
                hits=CTX.result('euk_rrna','euk18S_vs_silva.tsv'),
                taxonomy=CTX.result('euk_rrna','silva_tax.tsv.gz')
            params: root=EUK_ROOT, samples=CTX.samples
            threads: 16
            resources: mem_mb=48000, runtime=360, sample_slots=1
            conda: CTX.env('seqkit-blast')
            log: CTX.log('euk_rrna','shared','silva_similarity.log')
            shell:
                r"""
                test -s {input.silva:q}
                ROOT={params.root:q}
                W=$(mktemp -d "$ROOT/.silva.XXXXXX"); export TMPDIR="$W" GOMAXPROCS=1; trap 'rm -rf -- "$W"' EXIT
                : > {output.query:q}; n_ids=0
                for s in {params.samples:q}; do
                  awk -F'\t' '!/^#/ && $9 ~ /Name=18S_rRNA/ {{print $1":"($4-1)"-"$5"("$7")"}}' "$ROOT/$s.euk_rrna.gff" | sort -u > "$W/$s.ids"
                  n_ids=$((n_ids + $(wc -l < "$W/$s.ids")))
                  seqkit grep -n -f "$W/$s.ids" "$ROOT/$s.euk_rrna.fa" | seqkit rmdup -n 2>/dev/null | sed "s/^>/>$s|/" >> {output.query:q}
                done
                n_seq=$(grep -c '>' {output.query:q} || true)
                [ "$n_ids" -eq "$n_seq" ] || {{ echo "18S identifiers $n_ids differ from extracted sequences $n_seq" >&2; exit 1; }}
                gzip -dc {input.silva:q} | seqkit seq -w 0 | awk -v tax="$W/silva_tax.tsv" '
                  /^>/ {{ n++; h=substr($0,2); sp=index(h," "); print "s" n "\t" substr(h,1,sp-1) "\t" substr(h,sp+1) > tax; print ">s" n; next }}
                  {{ s=toupper($0); gsub(/U/,"T",s); print s }}' > "$W/silva_dna.fa"
                makeblastdb -in "$W/silva_dna.fa" -dbtype nucl -out "$W/silva_db" > {log:q} 2>&1
                blastn -task megablast -query {output.query:q} -db "$W/silva_db" -evalue 1e-20 -max_target_seqs 10 -num_threads {threads} \
                  -outfmt "6 qseqid stitle pident length qlen slen evalue bitscore" > {output.hits:q} 2>> {log:q}
                gzip -c "$W/silva_tax.tsv" > {output.taxonomy:q}
                """
        CTX.targets.extend(list(rules.euk_rrna_silva_similarity.output))
