"""Descriptive virus/MAG join; no treatment statistics or inferred infections."""
if CTX.enabled('mag_virus_integration'):
    _mvi=CTX.module('mag_virus_integration')
    def _mvi_input(key, fallback=None):
        value=_mvi.get(key)
        if value: return CTX.data_path(value)
        if fallback: return fallback
        raise ValueError('mag_virus_integration requires '+key)
    _mvi_meta=_mvi_input('metadata')
    _mvi_tax=_mvi_input('taxonomy',CTX.result('mag_catalog','taxonomy','mag_taxonomy.tsv') if CTX.enabled('mag_catalog') and CTX.module('mag_catalog').get('taxonomy',True) else None)
    _mvi_virus=_mvi_input('virus_abundance',CTX.result('result_summary','abundance.tsv') if CTX.enabled('result_summary') else None)
    _mvi_host=_mvi_input('host_evidence',CTX.result('host_prediction','virus_host_evidence.tsv') if CTX.enabled('host_prediction') else None)
    _mvi_func=_mvi_input('mag_function',CTX.result('mag_annotation','mag_function.tsv') if CTX.enabled('mag_annotation') else None)
    _mvi_ab=[CTX.data_path(p) for p in _mvi.get('mag_abundance',[])]
    if not _mvi_ab and CTX.enabled('mag_abundance'):
        _mvi_ab=expand(CTX.result('mag_abundance','{sample}','abundance.tsv'),sample=CTX.samples)
    if not _mvi_ab: raise ValueError('mag_virus_integration requires per-sample mag_abundance')
    rule mag_virus_matrix:
        input: metadata=_mvi_meta,taxonomy=_mvi_tax,abundance=_mvi_ab
        output: matrix=CTX.result('mag_virus_integration','mag_matrix.tsv'),unmapped=CTX.result('mag_virus_integration','unmapped.tsv'),provenance=CTX.result('mag_virus_integration','matrix.provenance.json')
        params: script=CTX.script('integration/integrate_mag_virome.py')
        conda: CTX.env('core-python')
        log: CTX.log('mag_virus_integration','shared','matrix.log')
        shell: 'python {params.script:q} matrix --metadata {input.metadata:q} --taxonomy {input.taxonomy:q} --abundance {input.abundance:q} --output {output.matrix:q} --provenance {output.provenance:q} > {log:q} 2>&1'
    rule mag_virus_join:
        input: evidence=_mvi_host,mag=rules.mag_virus_matrix.output.matrix,virus=_mvi_virus,taxonomy=_mvi_tax,function=_mvi_func
        output: joined=CTX.result('mag_virus_integration','virus_mag_by_sample.tsv'),unmatched=CTX.result('mag_virus_integration','host_predictions_not_MAG_specific.tsv'),function=CTX.result('mag_virus_integration','mag_function_evidence.tsv'),manifest=CTX.result('mag_virus_integration','deliverables.tsv'),provenance=CTX.result('mag_virus_integration','join.provenance.json')
        params: script=CTX.script('integration/integrate_mag_virome.py'),out=CTX.result('mag_virus_integration')
        conda: CTX.env('core-python')
        log: CTX.log('mag_virus_integration','shared','join.log')
        shell: 'python {params.script:q} hosts --evidence {input.evidence:q} --mag-abundance {input.mag:q} --virus-abundance {input.virus:q} --taxonomy {input.taxonomy:q} --function {input.function:q} --output {params.out:q} --provenance {output.provenance:q} > {log:q} 2>&1'
    CTX.targets.extend(list(rules.mag_virus_matrix.output)+list(rules.mag_virus_join.output))
