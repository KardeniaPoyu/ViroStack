"""Evidence integration from explicitly bound or enabled upstream products."""


def evidence_annotations(settings):
    if settings.get('annotations'):
        return CTX.data_path(settings['annotations'])
    if CTX.enabled('viral_annotation') and CTX.module('viral_annotation')['tools'].get('dramv', False):
        return CTX.result('viral_annotation', 'dramv', 'native.tsv')
    raise ValueError('Select DRAM-v annotation or provide annotations explicitly')


def evidence_abundance(settings):
    if settings.get('abundance'):
        return CTX.data_path(settings['abundance'])
    if CTX.enabled('viral_abundance'):
        return CTX.result('viral_abundance', 'votu_tpm.tsv')
    raise ValueError('Select viral abundance or provide abundance explicitly')


if CTX.enabled('amg_evidence'):
    AMG_SETTINGS = CTX.module('amg_evidence')
    AMG_ANNOTATIONS = evidence_annotations(AMG_SETTINGS)
    AMG_ABUNDANCE = evidence_abundance(AMG_SETTINGS)
    if AMG_SETTINGS.get('quality_summary'):
        AMG_QUALITY = CTX.data_path(AMG_SETTINGS['quality_summary'])
    elif CTX.enabled('catalog_quality'):
        AMG_QUALITY = CTX.result('catalog_quality', 'quality_summary.tsv')
    else:
        raise ValueError('AMG evidence requires representative-sequence CheckV quality_summary')
    rule evidence_amg:
        input: annotations=AMG_ANNOTATIONS, quality=AMG_QUALITY, abundance=AMG_ABUNDANCE
        output:
            genes=CTX.result('amg_evidence','genes.tsv'), votu=CTX.result('amg_evidence','votu_summary.tsv'), qc=CTX.result('amg_evidence','qc_summary.tsv')
        params: script=CTX.script('evidence/guarded_evidence.py'), helper=CTX.script('evidence/build_joint_amg_evidence.py'), contamination=AMG_SETTINGS['max_contamination']
        resources: mem_mb=8000, runtime=60, sample_slots=1
        conda: CTX.env('core-python')
        log: CTX.log('amg_evidence','shared','evidence.log')
        shell: 'python {params.script:q} amg --script {params.helper:q} --annotations {input.annotations:q} --checkv {input.quality:q} --abundance {input.abundance:q} --output {output.genes:q} --votu-summary {output.votu:q} --qc-summary {output.qc:q} --max-contamination {params.contamination} > {log:q} 2>&1'
    CTX.targets.extend(list(rules.evidence_amg.output))

if CTX.enabled('functional_summary'):
    FS_SETTINGS = CTX.module('functional_summary')
    if not FS_SETTINGS['mge']['enabled'] and not FS_SETTINGS['kegg']['enabled']:
        raise ValueError('functional_summary requires mge or kegg')
    if FS_SETTINGS['mge']['enabled']:
        MGE_ANNOTATIONS = evidence_annotations(FS_SETTINGS['mge'])
        MGE_ABUNDANCE = evidence_abundance(FS_SETTINGS['mge'])
        rule evidence_mge:
            input: annotations=MGE_ANNOTATIONS, abundance=MGE_ABUNDANCE
            output:
                genes=CTX.result('functional_summary','mge','mge_gene_evidence.tsv'),
                votu=CTX.result('functional_summary','mge','mge_votu_summary.tsv'),
                carrier=CTX.result('functional_summary','mge','mge_carrier_abundance.tsv'),
                manifest=CTX.result('functional_summary','mge','mge_evidence_manifest.tsv')
            params: script=CTX.script('evidence/build_mge_evidence.py'), out=CTX.result('functional_summary','mge')
            resources: mem_mb=8000, runtime=60, sample_slots=1
            conda: CTX.env('core-python')
            log: CTX.log('functional_summary','shared','mge.log')
            shell: 'python {params.script:q} --annotation {input.annotations:q} --abundance {input.abundance:q} --outdir {params.out:q} > {log:q} 2>&1'
        CTX.targets.extend(list(rules.evidence_mge.output))

    if FS_SETTINGS['kegg']['enabled']:
        KEGG_SETTINGS = FS_SETTINGS['kegg']
        if KEGG_SETTINGS.get('master'):
            KEGG_MASTER = CTX.data_path(KEGG_SETTINGS['master'])
        elif CTX.enabled('result_summary'):
            KEGG_MASTER = CTX.result('result_summary', 'annotation.tsv')
        else:
            raise ValueError('KEGG summary requires an explicit master annotation table or result_summary')
        if bool(KEGG_SETTINGS.get('abundance')) != bool(KEGG_SETTINGS.get('metadata')):
            raise ValueError('KEGG abundance and metadata must be supplied together')
        if KEGG_SETTINGS.get('abundance'):
            KEGG_ABUNDANCE = CTX.data_path(KEGG_SETTINGS['abundance'])
            KEGG_METADATA = CTX.data_path(KEGG_SETTINGS['metadata'])
        elif CTX.enabled('viral_abundance'):
            KEGG_ABUNDANCE = CTX.work('functional_summary','kegg','abundance_long.tsv')
            KEGG_METADATA = CTX.work('functional_summary','kegg','sample_metadata.tsv')
            rule evidence_kegg_abundance_adapter:
                input:
                    tpm=CTX.result('viral_abundance','votu_tpm.tsv'),
                    counts=CTX.result('viral_abundance','votu_counts_breadth_filtered.tsv'),
                    samples=CTX.config['samples']
                output: abundance=KEGG_ABUNDANCE, metadata=KEGG_METADATA
                params: script=CTX.script('evidence/abundance_adapter.py')
                resources: mem_mb=8000, runtime=60, sample_slots=1
                conda: CTX.env('core-python')
                log: CTX.log('functional_summary','shared','kegg_input.log')
                shell: 'python {params.script:q} --tpm {input.tpm:q} --counts {input.counts:q} --sample-table {input.samples:q} --abundance-out {output.abundance:q} --metadata-out {output.metadata:q} > {log:q} 2>&1'
        else:
            raise ValueError('KEGG summary requires viral abundance or explicit abundance and metadata')
        KEGG_DB = CTX.db('kegg_mapping')
        KEGG_FILES = [str(Path(KEGG_DB) / (prefix+layer+'.tsv')) for prefix in ('ko_to_',) for layer in ('pathway','module','brite')] + [str(Path(KEGG_DB)/(layer+'_list.tsv')) for layer in ('pathway','module','brite')]
        rule evidence_kegg:
            input: master=KEGG_MASTER, abundance=KEGG_ABUNDANCE, metadata=KEGG_METADATA, mapping=KEGG_FILES
            output:
                detail=CTX.result('functional_summary','kegg','kegg_ko_pathway_module_brite_detail.tsv'),
                pathway_tpm=CTX.result('functional_summary','kegg','kegg_pathway_tpm.tsv'),
                pathway_reads=CTX.result('functional_summary','kegg','kegg_pathway_mapped_reads.tsv'),
                module_tpm=CTX.result('functional_summary','kegg','kegg_module_tpm.tsv'),
                module_reads=CTX.result('functional_summary','kegg','kegg_module_mapped_reads.tsv'),
                brite_tpm=CTX.result('functional_summary','kegg','kegg_brite_tpm.tsv'),
                brite_reads=CTX.result('functional_summary','kegg','kegg_brite_mapped_reads.tsv'),
                manifest=CTX.result('functional_summary','kegg','kegg_aggregation_manifest.json')
            params: script=CTX.script('evidence/guarded_evidence.py'), helper=CTX.script('evidence/aggregate_kegg_modules.py'), database=KEGG_DB, out=CTX.result('functional_summary','kegg')
            resources: mem_mb=8000, runtime=60, sample_slots=1
            conda: CTX.env('core-python')
            log: CTX.log('functional_summary','shared','kegg.log')
            shell: 'python {params.script:q} kegg --script {params.helper:q} --master {input.master:q} --abundance {input.abundance:q} --metadata {input.metadata:q} --kofam-dir {params.database:q} --outdir {params.out:q} > {log:q} 2>&1'
        CTX.targets.extend(list(rules.evidence_kegg.output))
