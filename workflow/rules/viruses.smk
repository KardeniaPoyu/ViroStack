"""Selected viral callers and optional CheckV quality processing."""
import json
import shlex

if CTX.enabled('viral_detection'):
    _call_settings=CTX.module('viral_detection')
    _call_tools=[name for name,enabled in _call_settings.get('tools',{}).items() if enabled]
    if not _call_tools or set(_call_tools)-{'vibrant','virsorter2','deepvirfinder'}:
        raise ValueError('viral_detection.tools must select known callers')
    _call_envs={'vibrant':'vibrant','virsorter2':'virsorter2','deepvirfinder':'dvf'}
    _call_dbs={tool:CTX.db('dvf_models' if tool=='deepvirfinder' else tool) for tool in _call_tools}
    _call_models=CTX.db('vibrant_models') if 'vibrant' in _call_tools else ''
    _dvf_script=(CTX.data_path(_call_settings['deepvirfinder_script']) if _call_settings.get('deepvirfinder_script') else CTX.script('vendor/deepvirfinder/dvf.py')) if 'deepvirfinder' in _call_tools else ''
    for _tool in _call_tools: CTX.env(_call_envs[_tool])
    CTX.targets.extend(CTX.result('viral_detection',s,'status.json') for s in CTX.samples)
    rule viral_caller:
        input:
            contigs=lambda wc:CTX.contigs(wc.sample),
            asset=lambda wc:[_dvf_script] if wc.tool=='deepvirfinder' else []
        output:
            candidates=CTX.work('viral_detection','{sample}','{tool}','candidates.tsv'),
            status=CTX.work('viral_detection','{sample}','{tool}','status.json')
        wildcard_constraints: tool='|'.join(_call_tools)
        params:
            script=CTX.script('catalogs/call_viruses.py'),work=lambda wc:CTX.work('viral_detection',wc.sample,wc.tool,'native'),
            database=lambda wc:_call_dbs[wc.tool],
            models=lambda wc:_call_dbs[wc.tool] if wc.tool=='deepvirfinder' else _call_models if wc.tool=='vibrant' else '',
            source=lambda wc:_dvf_script if wc.tool=='deepvirfinder' else '',settings=json.dumps(_call_settings)
        threads: 16
        resources: mem_mb=128000, runtime=1440, sample_slots=1
        conda: lambda wc:CTX.env(_call_envs[wc.tool])
        log: CTX.log('viral_detection','{sample}','{tool}.log')
        shell:
            'python {params.script:q} --tool {wildcards.tool:q} --input {input.contigs:q} '
            '--database {params.database:q} --models {params.models:q} --script {params.source:q} '
            '--output {output.candidates:q} --status {output.status:q} --work {params.work:q} '
            '--log {log:q} --threads {threads} --settings {params.settings:q}'

    def _caller_merge_args(sample):
        args=[]
        for tool in _call_tools:
            args.extend(['--dvf-predictions' if tool=='deepvirfinder' else '--'+tool,CTX.work('viral_detection',sample,tool,'candidates.tsv')])
        if 'deepvirfinder' in _call_tools:args.extend(['--assembly',CTX.contigs(sample)])
        return shlex.join(args)

    rule merge_viral_candidates:
        input:
            calls=lambda wc:[CTX.work('viral_detection',wc.sample,t,'candidates.tsv') for t in _call_tools],
            statuses=lambda wc:[CTX.work('viral_detection',wc.sample,t,'status.json') for t in _call_tools],
            assembly=lambda wc:[CTX.contigs(wc.sample)] if 'deepvirfinder' in _call_tools else []
        output:
            fasta=CTX.result('viral_detection','{sample}','candidates.fna'),
            provenance=CTX.result('viral_detection','{sample}','sources.tsv'),status=CTX.result('viral_detection','{sample}','status.json')
        params:
            script=CTX.script('catalogs/merge_candidates.py'),callers=lambda wc:_caller_merge_args(wc.sample),
            minimum=_call_settings.get('deepvirfinder_min_length_bp',2000),score=_call_settings.get('deepvirfinder_score',0.7),pvalue=_call_settings.get('deepvirfinder_pvalue',0.05)
        conda: CTX.env('core-python')
        log: CTX.log('viral_detection','{sample}','merge.log')
        shell:
            'python {params.script:q} {params.callers} --output-fasta {output.fasta:q} '
            '--provenance {output.provenance:q} --status {output.status:q} '
            '--min-length {params.minimum} --min-score {params.score} --max-pvalue {params.pvalue} > {log:q} 2>&1'

if CTX.enabled('viral_quality'):
    _quality_db=CTX.db('checkv')
    CTX.targets.extend(CTX.result('viral_quality',s,'status.json') for s in CTX.samples)
    rule assess_viral_quality:
        input:
            fasta=lambda wc:CTX.candidates(wc.sample),
            provenance=lambda wc:[CTX.result('viral_detection',wc.sample,'sources.tsv')] if CTX.enabled('viral_detection') else []
        output:
            community=CTX.result('viral_quality','{sample}','community.fna'),genome=CTX.result('viral_quality','{sample}','genome_quality.fna'),
            uncertain=CTX.result('viral_quality','{sample}','uncertain.fna'),quality=CTX.result('viral_quality','{sample}','quality_summary.tsv'),
            decisions=CTX.result('viral_quality','{sample}','decisions.tsv'),viruses=CTX.result('viral_quality','{sample}','viruses.fna'),
            proviruses=CTX.result('viral_quality','{sample}','proviruses.fna'),status=CTX.result('viral_quality','{sample}','status.json')
        params:
            script=CTX.script('catalogs/quality.py'),database=_quality_db,
            source=lambda wc:shlex.join(['--provenance',CTX.result('viral_detection',wc.sample,'sources.tsv')]) if CTX.enabled('viral_detection') else '',
            out=lambda wc:CTX.result('viral_quality',wc.sample),work=lambda wc:CTX.work('viral_quality',wc.sample),settings=json.dumps(CTX.module('viral_quality'))
        threads: 8
        resources: mem_mb=32000, runtime=720, sample_slots=1
        conda: CTX.env('checkv')
        log: CTX.log('viral_quality','{sample}','checkv.log')
        shell:
            'python {params.script:q} --input {input.fasta:q} {params.source} --database {params.database:q} '
            '--output {params.out:q} --work {params.work:q} --log {log:q} --threads {threads} --settings {params.settings:q}'
