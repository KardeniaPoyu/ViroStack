"""Explicit BWA/CoverM abundance protocol with imported or produced catalog."""
import json
if CTX.enabled('viral_abundance'):
    _abundance_settings=CTX.module('viral_abundance')
    if _abundance_settings['protocol']!='bwa_coverm_primary_strict':raise ValueError('Unknown viral_abundance.protocol')
    _abundance_catalog=CTX.catalog()
    CTX.targets.append(CTX.result('viral_abundance','status.json'))
    CTX.targets.append(CTX.result('viral_abundance','mapping_policy_sensitivity.tsv'))
    rule viral_mapping_index:
        input: _abundance_catalog
        output: directory(CTX.work('viral_abundance','index'))
        params: script=CTX.script('abundance/map_reads.py'),work=CTX.work('viral_abundance','index-attempts')
        threads: 1
        resources: mem_mb=16000, runtime=240
        conda: CTX.env('abundance')
        log: CTX.log('viral_abundance','shared','index.log')
        shell: 'python {params.script:q} --task index --reference {input:q} --output {output:q} --work {params.work:q} --log {log:q}'

    rule viral_read_profiles:
        input:
            catalog=_abundance_catalog,index=rules.viral_mapping_index.output,
            r1=lambda wc:CTX.reads(wc.sample)[0],r2=lambda wc:CTX.reads(wc.sample)[1]
        output:
            primary=CTX.work('viral_abundance','profiles','{sample}.primary.coverm.tsv'),
            strict=CTX.work('viral_abundance','profiles','{sample}.strict.coverm.tsv'),
            status=CTX.work('viral_abundance','profiles','{sample}.status.json'),
            mapping=directory(CTX.result('viral_abundance','mapping','{sample}'))
        params:
            script=CTX.script('abundance/map_reads.py'),prefix=CTX.work('viral_abundance','index','reference.fna'),
            out=CTX.work('viral_abundance','profiles'),work=lambda wc:CTX.work('viral_abundance',wc.sample),settings=json.dumps(_abundance_settings)
        threads: 40
        resources: mem_mb=64000, runtime=720, sample_slots=1
        conda: CTX.env('abundance')
        log: CTX.log('viral_abundance','{sample}','mapping.log')
        shell:
            'python {params.script:q} --task map --reference {input.catalog:q} --prefix {params.prefix:q} '
            '--read1 {input.r1:q} --read2 {input.r2:q} --sample {wildcards.sample:q} '
            '--output {params.out:q} --work {params.work:q} --mapping-output {output.mapping:q} --log {log:q} --threads {threads} --settings {params.settings:q}'

    _abundance_files=['votu_read_filtered_counts.tsv','votu_counts_breadth_filtered.tsv','votu_tpm.tsv','votu_rpkm.tsv',
                      'votu_mean_depth.tsv','votu_reference_breadth_fraction.tsv','sample_mapping_summary.tsv']
    rule summarize_viral_abundance:
        input:
            samples=CTX.config['samples'],catalog=_abundance_catalog,
            profiles=[CTX.work('viral_abundance','profiles',s+'.'+p+'.coverm.tsv') for s in CTX.samples for p in ('primary','strict')],
            statuses=[CTX.work('viral_abundance','profiles',s+'.status.json') for s in CTX.samples]
        output:
            matrices=[CTX.result('viral_abundance',prefix+name) for prefix in ('','strict_') for name in _abundance_files],
            status=CTX.result('viral_abundance','status.json')
        params:
            script=CTX.script('abundance/summarize.py'),profiles=CTX.work('viral_abundance','profiles'),out=CTX.result('viral_abundance'),
            primary=_abundance_settings['primary']['breadth_fraction'],strict=_abundance_settings['strict']['breadth_fraction']
        resources: mem_mb=8000, runtime=120
        conda: CTX.env('core-python')
        log: CTX.log('viral_abundance','shared','summary.log')
        shell:
            'python {params.script:q} --samples {input.samples:q} --catalog {input.catalog:q} --profiles {params.profiles:q} '
            '--output {params.out:q} --log {log:q} --primary-breadth {params.primary} --strict-breadth {params.strict}'

    rule viral_mapping_sensitivity:
        input:
            primary=CTX.result('viral_abundance','votu_tpm.tsv'),
            strict=CTX.result('viral_abundance','strict_votu_tpm.tsv')
        output: CTX.result('viral_abundance','mapping_policy_sensitivity.tsv')
        params: script=CTX.script('abundance/compare_policies.py')
        conda: CTX.env('core-python')
        log: CTX.log('viral_abundance','shared','mapping_policy_sensitivity.log')
        shell:
            'python {params.script:q} --primary {input.primary:q} --strict {input.strict:q} '
            '--output {output:q} > {log:q} 2>&1'
