"""Host prediction is an independent module, never an implicit MAG deliverable."""
if CTX.enabled('host_prediction'):
    HOST_SETTINGS = CTX.module('host_prediction')
    HOST_MODE = HOST_SETTINGS.get('mode', 'default')
    if HOST_MODE not in ('default', 'custom', 'both'):
        raise ValueError('host_prediction.mode must be default, custom or both')
    HOST_SCRIPT = CTX.script('host/iphop.py')
    HOST_QUERY = CTX.catalog()
    HOST_DATABASE = CTX.db('iphop')
    HOST_CUSTOM_RECORD = None
    if HOST_MODE in ('custom', 'both'):
        HOST_GENOMES = CTX.mags()
        HOST_DATABASE_MANIFEST = CTX.databases['iphop'].get('manifest')
        if not HOST_DATABASE_MANIFEST:
            raise ValueError('Custom host prediction requires databases.iphop.manifest')
        if HOST_SETTINGS.get('build_trees'):
            if not all(HOST_SETTINGS.get(k) for k in ('taxonomy', 'gtdb_release', 'compatibility_evidence')):
                raise ValueError('Building host trees requires taxonomy, gtdb_release and compatibility_evidence')
            HOST_TAXONOMY = CTX.data_path(HOST_SETTINGS['taxonomy'])
            HOST_COMPATIBILITY = CTX.data_path(HOST_SETTINGS['compatibility_evidence'])
            HOST_GTDB = CTX.db('gtdb')
            HOST_GTDB_MANIFEST = CTX.databases['gtdb'].get('manifest')
            if not HOST_GTDB_MANIFEST:
                raise ValueError('Building host trees requires databases.gtdb.manifest')
            HOST_TREES = CTX.work('host_prediction', 'trees')
            HOST_TREE_MANIFEST = CTX.work('host_prediction', 'tree_manifest.json')
            rule host_build_trees:
                input: genomes=HOST_GENOMES, taxonomy=HOST_TAXONOMY, evidence=HOST_COMPATIBILITY, database_manifest=HOST_DATABASE_MANIFEST, gtdb_manifest=HOST_GTDB_MANIFEST
                output: trees=directory(HOST_TREES), manifest=HOST_TREE_MANIFEST
                params: script=CTX.script('host/build_trees.py'), database=HOST_GTDB, release=HOST_SETTINGS['gtdb_release'], bacteria=HOST_SETTINGS.get('bacteria_outgroup') or '', archaea=HOST_SETTINGS.get('archaea_outgroup') or ''
                threads: 8
                resources: mem_mb=64000, runtime=2880, sample_slots=1
                conda: CTX.env('gtdbtk')
                log: CTX.log('host_prediction', 'shared', 'trees.log')
                shell: 'python {params.script:q} --genomes {input.genomes:q} --taxonomy {input.taxonomy:q} --compatibility {input.evidence:q} --database-manifest {input.database_manifest:q} --gtdb-manifest {input.gtdb_manifest:q} --database {params.database:q} --release {params.release:q} --bacteria-outgroup {params.bacteria:q} --archaea-outgroup {params.archaea:q} --out {output.trees:q} --manifest {output.manifest:q} --threads {threads} > {log:q} 2>&1'
        else:
            if not HOST_SETTINGS.get('gtdb_trees') or not HOST_SETTINGS.get('tree_manifest'):
                raise ValueError('Custom host prediction requires explicit compatible gtdb_trees and tree_manifest')
            HOST_TREES = CTX.data_path(HOST_SETTINGS['gtdb_trees'])
            HOST_TREE_MANIFEST = CTX.data_path(HOST_SETTINGS['tree_manifest'])
        HOST_CUSTOM_RECORD = CTX.result('host_prediction', 'custom', 'custom_database.json')
        rule host_custom_database:
            input: genomes=HOST_GENOMES, trees=HOST_TREES, tree_manifest=HOST_TREE_MANIFEST, database_manifest=HOST_DATABASE_MANIFEST
            output: record=HOST_CUSTOM_RECORD, database=directory(CTX.result('host_prediction', 'custom', 'database'))
            params: script=HOST_SCRIPT, database=HOST_DATABASE, out=CTX.result('host_prediction', 'custom')
            threads: 8
            resources: mem_mb=64000, runtime=1440, sample_slots=1
            conda: CTX.env('iphop')
            log: CTX.log('host_prediction', 'shared', 'custom-database.log')
            shell: 'python {params.script:q} custom --genomes {input.genomes:q} --trees {input.trees:q} --tree-manifest {input.tree_manifest:q} --database-manifest {input.database_manifest:q} --database {params.database:q} --out {params.out:q} --threads {threads} > {log:q} 2>&1'

    rule host_prediction:
        input: query=HOST_QUERY, custom=[HOST_CUSTOM_RECORD, rules.host_custom_database.output.database] if HOST_MODE == 'custom' else []
        output: record=CTX.result('host_prediction', 'prediction', 'predictions.json'), native=directory(CTX.result('host_prediction', 'prediction', 'native'))
        params: script=HOST_SCRIPT, database=HOST_DATABASE, out=CTX.result('host_prediction', 'prediction'), custom=('--custom-record '+__import__('shlex').quote(HOST_CUSTOM_RECORD)) if HOST_MODE == 'custom' else ''
        threads: 8
        resources: mem_mb=64000, runtime=1440, sample_slots=1
        conda: CTX.env('iphop')
        log: CTX.log('host_prediction', 'shared', 'iphop.log')
        shell: 'python {params.script:q} predict --query {input.query:q} --database {params.database:q} --out {params.out:q} --threads {threads} {params.custom} > {log:q} 2>&1'
    CTX.targets.extend(list(rules.host_prediction.output))
    if HOST_MODE == 'both':
        rule host_prediction_custom:
            input: query=HOST_QUERY, record=HOST_CUSTOM_RECORD, db=rules.host_custom_database.output.database
            output: record=CTX.result('host_prediction', 'custom_prediction', 'predictions.json'), native=directory(CTX.result('host_prediction', 'custom_prediction', 'native'))
            params: script=HOST_SCRIPT, database=HOST_DATABASE, out=CTX.result('host_prediction', 'custom_prediction')
            threads: 8
            resources: mem_mb=64000, runtime=1440, sample_slots=1
            conda: CTX.env('iphop')
            log: CTX.log('host_prediction', 'shared', 'iphop-custom.log')
            shell: 'python {params.script:q} predict --query {input.query:q} --database {params.database:q} --out {params.out:q} --threads {threads} --custom-record {input.record:q} > {log:q} 2>&1'
        CTX.targets.extend(list(rules.host_prediction_custom.output))

    if HOST_SETTINGS.get('tool_evidence', False):
        HOST_EVIDENCE_MODES = ['prediction', 'custom_prediction'] if HOST_MODE == 'both' else ['prediction']
        rule host_tool_evidence:
            input: native=CTX.result('host_prediction', '{prediction}', 'native'), record=CTX.result('host_prediction', '{prediction}', 'predictions.json')
            output: table=CTX.result('host_prediction', '{prediction}', 'iphop_tool_evidence.tsv'), provenance=CTX.result('host_prediction', '{prediction}', 'iphop_tool_evidence_provenance.json')
            wildcard_constraints: prediction='|'.join(HOST_EVIDENCE_MODES)
            params: script=CTX.script('host/tool_evidence.py')
            conda: CTX.env('core-python')
            log: CTX.log('host_prediction', '{prediction}', 'tool-evidence.log')
            shell: 'python {params.script:q} --native {input.native:q} --record {input.record:q} --output {output.table:q} --provenance {output.provenance:q} > {log:q} 2>&1'
        CTX.targets.extend(expand(CTX.result('host_prediction', '{prediction}', 'iphop_tool_evidence.tsv'), prediction=HOST_EVIDENCE_MODES))
        CTX.targets.extend(expand(CTX.result('host_prediction', '{prediction}', 'iphop_tool_evidence_provenance.json'), prediction=HOST_EVIDENCE_MODES))

if CTX.enabled('host_prediction'):
    import json
    _host_records=[]
    if HOST_MODE in ('default','both'):
        _host_records.append(['default',CTX.result('host_prediction','prediction','native'),CTX.result('host_prediction','prediction','predictions.json')])
    if HOST_MODE in ('custom','both'):
        _host_prediction_dir='custom_prediction' if HOST_MODE=='both' else 'prediction'
        _host_records.append(['custom',CTX.result('host_prediction',_host_prediction_dir,'native'),CTX.result('host_prediction',_host_prediction_dir,'predictions.json')])
    rule host_evidence_long:
        input: [p for _,native,record in _host_records for p in (native,record)]
        output: table=CTX.result('host_prediction','virus_host_evidence.tsv'), provenance=CTX.result('host_prediction','virus_host_evidence.provenance.json')
        params: script=CTX.script('integration/mag_deliver.py'), inputs=json.dumps({'records':_host_records})
        conda: CTX.env('core-python')
        log: CTX.log('host_prediction','shared','host-long.log')
        shell: 'python {params.script:q} hosts --inputs {params.inputs:q} --output {output.table:q} --provenance {output.provenance:q} > {log:q} 2>&1'
    CTX.targets.extend(list(rules.host_evidence_long.output))
