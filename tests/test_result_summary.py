"""Small source-priority, evidence-state, and catalog quality fixtures."""
import csv,importlib.util,json,subprocess,sys
from pathlib import Path

import pytest
import yaml

ROOT=Path(__file__).resolve().parents[1]
SUMMARY=ROOT/'workflow/scripts/summary/build.py'
sys.path.insert(0,str(ROOT/'workflow/scripts/catalogs'))


def run_summary(tmp_path,files,metadata=''):
    catalog=tmp_path/'catalog.fna'
    if not catalog.exists():catalog.write_text('>v1\nACGT\n>v2\nAAAA\n')
    out=tmp_path/'out'
    result=subprocess.run([sys.executable,str(SUMMARY),'--catalog',str(catalog),'--sources',json.dumps(files),
        '--statuses','{}','--metadata',metadata,'--out',str(out)],capture_output=True,text=True)
    return result,out


def read(path):
    with path.open() as handle:return list(csv.DictReader(handle,delimiter='\t'))


def test_unselected_sources_remain_not_run(tmp_path):
    result,out=run_summary(tmp_path,{})
    assert result.returncode==0,result.stdout+result.stderr
    rows=read(out/'annotation.tsv')
    assert all(row['phabox_state']=='not_run' and row['phabox_lifestyle']=='' and row['consensus_source']=='' for row in rows)
    assert json.loads((out/'status.json').read_text())['abundance']=='not_run'
    assert read(out/'host_coupling.tsv')==[] and read(out/'lifestyle_by_sample.tsv')==[]


def test_source_priority_and_host_lifestyle_summaries(tmp_path):
    phabox=tmp_path/'phabox.tsv';phabox.write_text('Accession\tLineage\tTYPE\tPhaTYPScore\tHost\tCHERRYScore\tMethod\nv1\tfamily:PhageFamily\ttemperate\t0.9\tHostA\t80\tCHERRY\n')
    genomad=tmp_path/'genomad.tsv';genomad.write_text('seq_name\tlineage\tagreement\ttaxid\nv1\tViruses;realm;kingdom;phylum;class\t1\t1\n')
    imgvr=tmp_path/'imgvr.tsv';imgvr.write_text('v1\tu1|x\t96\t4\t0\t0\t1\t4\t1\t4\t1e-20\t200\t4\t4\n')
    meta=tmp_path/'imgvr_meta.tsv';meta.write_text('UVIG\tTaxonomic classification\tHost taxonomy prediction\tHost prediction method\nu1\tr__Realm;p__P\tHostB\tmethod\n')
    files={k:str(v) for k,v in [('phabox',phabox),('genomad',genomad),('imgvr',imgvr),('imgvr_metadata',meta)]}
    for name in ('counts','tpm','rpkm','mean_depth'):
        path=tmp_path/(name+'.tsv');path.write_text('vOTU\tS1\nv1\t2\nv2\t0\n');files[name]=str(path)
    result,out=run_summary(tmp_path,files)
    assert result.returncode==0,result.stdout+result.stderr
    rows=read(out/'annotation.tsv');assert rows[0]['consensus_source']=='IMGVR_strict'
    assert rows[0]['phabox_lifestyle']=='temperate' and rows[1]['iphop_state']=='not_run'
    abundance=read(out/'abundance.tsv');assert [(x['sample_id'],x['votu'],x['tpm']) for x in abundance]==[('S1','v1','2'),('S1','v2','0')]
    host=read(out/'host_coupling.tsv');assert {(x['source'],x['host']) for x in host}=={('phabox2','HostA'),('imgvr','HostB')}
    lifestyle=read(out/'lifestyle_by_sample.tsv');assert {x['lifestyle'] for x in lifestyle}=={'temperate','Unresolved'}
    assert all('not confirmed infection' in x['evidence'] for x in read(out/'host_coupling_aggregates.tsv'))


def test_rejects_unmatched_matrix_ids(tmp_path):
    files={}
    for name in ('counts','tpm','rpkm','mean_depth'):
        path=tmp_path/(name+'.tsv');path.write_text('vOTU\tS1\nv1\t2\n');files[name]=str(path)
    result,_=run_summary(tmp_path,files)
    assert result.returncode!=0 and 'matrix/catalog ID mismatch' in result.stderr


def test_catalog_quality_uses_same_catalog_ids(tmp_path,monkeypatch):
    spec=importlib.util.spec_from_file_location('catalog_quality',ROOT/'workflow/scripts/summary/catalog_quality.py')
    module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
    source=tmp_path/'catalog.fa';source.write_text('>v1\nACGT\n')
    def fake_run(argv,log):
        native=Path(argv[3]);native.mkdir(parents=True)
        (native/'quality_summary.tsv').write_text('contig_id\tcheckv_quality\nv1\tHigh-quality\n')
        (native/'complete_genomes.tsv').write_text('contig_id\n')
        (native/'contamination.tsv').write_text('contig_id\n')
    monkeypatch.setattr(module,'run',fake_run)
    out=tmp_path/'quality';monkeypatch.setattr(sys,'argv',['quality','--input',str(source),'--database',str(tmp_path),
        '--output',str(out),'--work',str(tmp_path/'work'),'--log',str(tmp_path/'log')])
    module.main()
    assert read(out/'quality_summary.tsv')[0]['contig_id']=='v1'
    assert json.loads((out/'status.json').read_text())['scope']=='catalog_representatives'


def test_summary_and_catalog_quality_are_independent_in_dag(tmp_path):
    import shutil
    command=shutil.which('snakemake')
    if not command:pytest.skip('Snakemake unavailable')
    (tmp_path/'catalog.fna').write_text('>v1\nACGT\n')
    (tmp_path/'db').mkdir()
    (tmp_path/'databases.yaml').write_text(yaml.safe_dump({'checkv':{'path':'db','version':'fixture'}}))
    config={'schema_version':1,'defaults_contract': 1, 'project':{'id':'fixture','root':str(tmp_path)},'assay':'metagenome',
            'run':{'directory':'run'},'inputs':{'viral_catalog':'catalog.fna'},'databases':'databases.yaml',
            'modules':{'result_summary':{'enabled':True}}}
    config_file=tmp_path/'config.yaml';config_file.write_text(yaml.safe_dump(config))
    def inspect():
        return subprocess.run([command,'-s',str(ROOT/'workflow/Snakefile'),'--configfile',str(config_file),
            '--directory',str(tmp_path/'run'),'--runtime-source-cache-path',str(tmp_path/'cache'),
            '--cores','1','--rerun-triggers','mtime','--dry-run'],capture_output=True,text=True)
    first=inspect();assert first.returncode==0,first.stdout+first.stderr
    assert 'rule build_result_summary' in first.stdout and 'rule assess_catalog_quality' not in first.stdout
    config['modules']['catalog_quality']={'enabled':True};config_file.write_text(yaml.safe_dump(config))
    second=inspect();assert second.returncode==0,second.stdout+second.stderr
    assert 'rule assess_catalog_quality' in second.stdout and 'quality_summary.tsv' in second.stdout


def test_taxonomy_priority_uses_genomad_when_imgvr_below_strict_cutoff(tmp_path):
    phabox=tmp_path/'phabox.tsv';phabox.write_text('Accession\tLineage\nv1\tfamily:PhageFamily\n')
    genomad=tmp_path/'genomad.tsv';genomad.write_text('seq_name\tlineage\nv1\tViruses;realm;kingdom;phylum;class\n')
    imgvr=tmp_path/'imgvr.tsv';imgvr.write_text('v1\tu1|x\t94\t4\t0\t0\t1\t4\t1\t4\t1e-20\t200\t4\t4\n')
    meta=tmp_path/'meta.tsv';meta.write_text('UVIG\tTaxonomic classification\nu1\tr__Realm;p__P\n')
    result,out=run_summary(tmp_path,{k:str(v) for k,v in [('phabox',phabox),('genomad',genomad),('imgvr',imgvr),('imgvr_metadata',meta)]})
    assert result.returncode==0,result.stdout+result.stderr
    assert read(out/'annotation.tsv')[0]['consensus_source']=='geNomAD'


def test_summary_dag_uses_only_selected_annotation_source(tmp_path):
    import shutil
    command=shutil.which('snakemake')
    if not command:pytest.skip('Snakemake unavailable')
    (tmp_path/'catalog.fna').write_text('>v1\nACGT\n');(tmp_path/'db').mkdir()
    (tmp_path/'databases.yaml').write_text(yaml.safe_dump({'phabox':{'path':'db','version':'fixture'}}))
    config={'schema_version':1,'defaults_contract': 1, 'project':{'id':'fixture','root':str(tmp_path)},'assay':'metagenome',
        'run':{'directory':'run'},'inputs':{'viral_catalog':'catalog.fna'},'databases':'databases.yaml',
        'modules':{'result_summary':{'enabled':True},'viral_annotation':{'enabled':True,'parameters':{'tools':{'phabox':True}}}}}
    file=tmp_path/'config.yaml';file.write_text(yaml.safe_dump(config))
    result=subprocess.run([command,'-s',str(ROOT/'workflow/Snakefile'),'--configfile',str(file),
        '--directory',str(tmp_path/'run'),'--runtime-source-cache-path',str(tmp_path/'cache'),
        '--cores','1','--rerun-triggers','mtime','--dry-run'],capture_output=True,text=True)
    assert result.returncode==0,result.stdout+result.stderr
    assert 'wildcards: tool=phabox' in result.stdout
    for name in ('genomad','imgvr','dramv','eggnog'):assert f'wildcards: tool={name}' not in result.stdout
    assert 'rule assess_catalog_quality' not in result.stdout


def test_genomad_producer_taxonomy_supplies_consensus(tmp_path,monkeypatch):
    spec=importlib.util.spec_from_file_location('genomad_test_adapter',ROOT/'workflow/scripts/annotation/run_tool.py')
    module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
    catalog=tmp_path/'catalog.fna';catalog.write_text('>v1\nACGT\n')
    def fake_run(argv,log):
        native=Path(argv[5]);(native/'query_summary').mkdir(parents=True);(native/'query_annotate').mkdir()
        (native/'query_summary/query_virus_summary.tsv').write_text('seq_name\tlength\tvirus_score\nv1\t4\t0.99\n')
        (native/'query_annotate/query_taxonomy.tsv').write_text('seq_name\tlineage\tagreement\ttaxid\nv1\tViruses;realm;kingdom;phylum;class\t0.9\t123\n')
    monkeypatch.setattr(module,'run',fake_run)
    output=tmp_path/'genomad';monkeypatch.setattr(sys,'argv',['run_tool.py','--tool','genomad','--input',str(catalog),
        '--database',str(tmp_path),'--output',str(output),'--work',str(tmp_path/'work'),'--log',str(tmp_path/'log')])
    module.main()
    result,out=run_summary(tmp_path,{'genomad':str(output/'taxonomy.tsv')})
    assert result.returncode==0,result.stdout+result.stderr
    row=read(out/'annotation.tsv')[0]
    assert row['consensus_source']=='geNomAD' and row['genomad_class']=='class'
    assert row['genomad_agreement']=='0.9' and row['genomad_taxid']=='123'


def test_low_breadth_count_and_tpm_are_both_filtered(tmp_path):
    spec=importlib.util.spec_from_file_location('coverm_for_summary',ROOT/'workflow/scripts/abundance/aggregate_coverm.py')
    module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
    data={'S1':{'v1':{'counts':25,'tpm':10,'rpkm':8,'mean_depth':3,'breadth_fraction':0.2},
                'v2':{'counts':5,'tpm':2,'rpkm':1,'mean_depth':1,'breadth_fraction':0.9}}}
    files={}
    for name,metric in [('counts','counts'),('tpm','tpm'),('rpkm','rpkm'),('mean_depth','mean_depth')]:
        path=tmp_path/(name+'.tsv');module.matrix(path,['v1','v2'],['S1'],data,metric,0.75);files[name]=str(path)
    raw=tmp_path/'raw_counts.tsv';module.matrix(raw,['v1','v2'],['S1'],data,'counts',None)
    assert read(raw)[0]['S1']=='25.000000'
    result,out=run_summary(tmp_path,files)
    assert result.returncode==0,result.stdout+result.stderr
    rows=read(out/'abundance.tsv')
    assert float(rows[0]['count'])==0 and float(rows[0]['tpm'])==0
    assert float(rows[1]['count'])==5 and float(rows[1]['tpm'])==2


def test_dag_declares_genomad_taxonomy_and_breadth_filtered_counts(tmp_path):
    import shutil
    command=shutil.which('snakemake')
    if not command:pytest.skip('Snakemake unavailable')
    (tmp_path/'catalog.fna').write_text('>v1\nACGT\n')
    (tmp_path/'samples.tsv').write_text('sample\tread1\tread2\nS1\tr1.fq\tr2.fq\n')
    for name in ('r1.fq','r2.fq'):(tmp_path/name).write_text('@r\nACGT\n+\nIIII\n')
    (tmp_path/'db').mkdir();(tmp_path/'databases.yaml').write_text(yaml.safe_dump({'genomad':{'path':'db','version':'fixture'}}))
    config={'schema_version':1,'defaults_contract': 1, 'project':{'id':'fixture','root':str(tmp_path)},'assay':'metagenome',
        'samples':'samples.tsv','run':{'directory':'run'},'inputs':{'viral_catalog':'catalog.fna'},'databases':'databases.yaml',
        'modules':{'result_summary':{'enabled':True},'viral_abundance':{'enabled':True},
                   'viral_annotation':{'enabled':True,'parameters':{'tools':{'genomad':True}}}}}
    file=tmp_path/'config.yaml';file.write_text(yaml.safe_dump(config))
    result=subprocess.run([command,'-s',str(ROOT/'workflow/Snakefile'),'--configfile',str(file),
        '--directory',str(tmp_path/'run'),'--runtime-source-cache-path',str(tmp_path/'cache'),
        '--cores','1','--rerun-triggers','mtime','--dry-run'],capture_output=True,text=True)
    assert result.returncode==0,result.stdout+result.stderr
    assert 'rule viral_annotation_genomad' in result.stdout
    assert 'viral_annotation/genomad/taxonomy.tsv' in result.stdout
    for tool in ('phabox','imgvr','dramv','eggnog'):assert f'wildcards: tool={tool}' not in result.stdout
    start=result.stdout.index('rule build_result_summary:')
    job=result.stdout[start:result.stdout.index('\n\n',start)]
    assert 'votu_counts_breadth_filtered.tsv' in job
    assert 'votu_read_filtered_counts.tsv' not in job
