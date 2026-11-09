"""Internal gene prediction shared by only modules that need proteins."""
_gene_required = (
    CTX.enabled('functional_annotation')
    or (CTX.enabled('marker_tree') and not CTX.module('marker_tree').get('proteins'))
    or (CTX.enabled('viral_annotation') and CTX.module('viral_annotation').get('tools',{}).get('eggnog',False))
    or (CTX.enabled('reference_annotation') and any(CTX.module('reference_annotation')[key].get('enabled',False) for key in ('refseq_viral','envhogdb_mmseqs')))
    or (CTX.enabled('defense') and CTX.module('defense').get('target','viruses') in ('viruses','both'))
)
if _gene_required and not CTX.config.get('inputs',{}).get('proteins'):
    rule predict_viral_genes:
        input: CTX.catalog()
        output:
            proteins=CTX.work('genes','proteins.faa'),genes=CTX.work('genes','genes.fna'),
            gff=CTX.work('genes','genes.gff'),stat=CTX.work('genes','genes.stat'),status=CTX.work('genes','status.json')
        params: script=CTX.script('annotation/genes.py'),out=CTX.work('genes')
        threads: 1
        resources: mem_mb=8000, runtime=240
        conda: CTX.env('prodigal')
        log: CTX.log('genes','shared','prodigal.log')
        shell: 'python {params.script:q} --input {input:q} --output {params.out:q} --log {log:q}'
