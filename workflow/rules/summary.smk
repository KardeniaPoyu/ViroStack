"""Source-preserving optional catalog annotation and abundance summaries."""
import json
if CTX.enabled('result_summary'):
    _summary_options=CTX.module('result_summary')
    _summary_imports=_summary_options.get('imports',{})
    _summary_sources={name:CTX.data_path(path) for name,path in _summary_imports.items() if path}
    _summary_statuses={}
    if CTX.enabled('viral_annotation'):
        for _tool,_selected in CTX.module('viral_annotation').get('tools',{}).items():
            if _selected and _tool not in _summary_sources:
                _summary_sources[_tool]=CTX.result('viral_annotation',_tool,'taxonomy.tsv' if _tool=='genomad' else 'native.tsv')
                _summary_statuses[_tool]=CTX.result('viral_annotation',_tool,'status.json')
    if CTX.enabled('host_prediction') and 'iphop' not in _summary_sources:
        _summary_sources['iphop_record']=CTX.result('host_prediction','prediction','predictions.json')
    if CTX.enabled('catalog_quality') and 'checkv' not in _summary_sources:
        _summary_sources['checkv']=CTX.result('catalog_quality','quality_summary.tsv')
        _summary_statuses['checkv']=CTX.result('catalog_quality','status.json')
    if CTX.enabled('viral_catalog'):
        for _name,_file in (('members','members.tsv'),('clusters','clusters.tsv')):
            if _name not in _summary_sources:_summary_sources[_name]=CTX.result('viral_catalog',_file)
    if CTX.enabled('viral_abundance'):
        for _name,_file in (('counts','votu_counts_breadth_filtered.tsv'),('tpm','votu_tpm.tsv'),('rpkm','votu_rpkm.tsv'),('mean_depth','votu_mean_depth.tsv')):
            if _name not in _summary_sources:_summary_sources[_name]=CTX.result('viral_abundance',_file)
    if any(k in _summary_sources for k in ('counts','tpm','rpkm','mean_depth')) and not all(k in _summary_sources for k in ('counts','tpm','rpkm','mean_depth')):
        raise ValueError('result_summary requires all four abundance matrices or none')
    if ('members' in _summary_sources) != ('clusters' in _summary_sources):
        raise ValueError('result_summary requires both members and clusters or neither')
    _summary_metadata=CTX.config['samples'] or ''
    CTX.targets.append(CTX.result('result_summary','status.json'))
    rule build_result_summary:
        input:
            catalog=CTX.catalog(),sources=list(_summary_sources.values()),statuses=list(_summary_statuses.values()),
            metadata=[_summary_metadata] if _summary_metadata else []
        output:
            annotation=CTX.result('result_summary','annotation.tsv'),abundance=CTX.result('result_summary','abundance.tsv'),
            states=CTX.result('result_summary','sources.tsv'),status=CTX.result('result_summary','status.json'),
            lifestyle=CTX.result('result_summary','lifestyle_by_sample.tsv'),
            lifestyle_summary=CTX.result('result_summary','lifestyle_summary.tsv'),
            host=CTX.result('result_summary','host_coupling.tsv'),
            host_summary=CTX.result('result_summary','host_coupling_aggregates.tsv')
        params:
            script=CTX.script('summary/build.py'),sources=json.dumps(_summary_sources),statuses=json.dumps(_summary_statuses),
            metadata=_summary_metadata,out=CTX.result('result_summary')
        conda: CTX.env('core-python')
        log: CTX.log('result_summary','shared','summary.log')
        shell:
            'python {params.script:q} --catalog {input.catalog:q} --sources {params.sources:q} --statuses {params.statuses:q} '
            '--metadata {params.metadata:q} --out {params.out:q} > {log:q} 2>&1'
