"""Independent MAG construction, quality, catalog, abundance and annotation."""
import json
from pathlib import Path

MAG_MODULES = ('mag_binning', 'mag_quality', 'mag_catalog', 'mag_abundance', 'mag_annotation')
if any(CTX.enabled(m) for m in MAG_MODULES):
    MAG_ROOT = CTX.work('mag')
    MAG_CONFIG = CTX.work('mag', 'effective.json')
    MAG_SCRIPT = CTX.script('mag/operations.py')
    MAG_PARAMETERS = {}
    for module in MAG_MODULES:
        if CTX.enabled(module):
            MAG_PARAMETERS.update(CTX.module(module))
    MAG_PARAMETERS.setdefault('id_prefix', 'MAG')
    MAG_PARAMETERS.setdefault('min_contig_bp', 2500)
    MAG_PARAMETERS.setdefault('completeness', 50)
    MAG_PARAMETERS.setdefault('contamination', 10)
    MAG_PARAMETERS.setdefault('hq_completeness', 90)
    MAG_PARAMETERS.setdefault('hq_contamination', 5)
    MAG_PARAMETERS.setdefault('primary_ani', 0.90)
    MAG_PARAMETERS.setdefault('secondary_ani', 0.95)
    MAG_PARAMETERS.setdefault('aligned_fraction', 0.30)
    MAG_PARAMETERS.setdefault('gtdb_release', 'r232')

    def mag_external_genomes(module):
        configured = CTX.module(module).get('genomes') or CTX.config.get('inputs', {}).get('mags')
        if not configured:
            raise ValueError(f'modules.{module}: provide genomes or enable the required upstream module')
        return CTX.data_path(configured)

    MAG_QUALITY_SOURCE = CTX.module('mag_quality').get('source', 'auto') if CTX.enabled('mag_quality') else 'auto'
    MAG_COLLECTION_MODE = CTX.module('mag_collection').get('mode', 'selected') if CTX.enabled('mag_collection') else None
    if MAG_QUALITY_SOURCE not in ('auto', 'collection'):
        raise ValueError('mag_quality.source must be auto or collection')
    MAG_CANDIDATES = CTX.work('mag', 'dastool', 'bins') if CTX.enabled('mag_binning') else None
    if MAG_QUALITY_SOURCE == 'collection':
        if MAG_COLLECTION_MODE != 'candidates':
            raise ValueError('mag_quality.source=collection requires mag_collection candidates mode')
        if CTX.enabled('mag_binning') or CTX.module('mag_quality').get('genomes') or CTX.config.get('inputs',{}).get('mags'):
            raise ValueError('Conflicting MAG quality sources')
        MAG_CANDIDATES = CTX.result('mag_collection','genomes')
    elif CTX.enabled('mag_quality') and MAG_COLLECTION_MODE == 'candidates':
        raise ValueError('Select mag_quality.source=collection for the candidate collection')
    if CTX.enabled('mag_quality') and not MAG_CANDIDATES:
        MAG_EXTERNAL_CANDIDATES = mag_external_genomes('mag_quality')
        MAG_CANDIDATES = CTX.work('mag', 'imported_candidates', 'genomes')
    MAG_SELECTED = CTX.work('mag', 'select', 'bins') if CTX.enabled('mag_quality') else None
    MAG_QUALITY = CTX.result('mag_quality', 'quality.tsv') if CTX.enabled('mag_quality') else None
    MAG_CATALOG_SOURCE = CTX.module('mag_catalog').get('source', 'auto') if CTX.enabled('mag_catalog') else 'auto'
    if MAG_CATALOG_SOURCE not in ('auto', 'collection'):
        raise ValueError('mag_catalog.source must be auto or collection')
    if CTX.enabled('mag_catalog') and CTX.enabled('mag_collection') and MAG_CATALOG_SOURCE != 'collection':
        if not (MAG_COLLECTION_MODE == 'candidates' and MAG_QUALITY_SOURCE == 'collection'):
            raise ValueError('Explicitly select mag_catalog.source=collection or disable mag_collection')
    if MAG_CATALOG_SOURCE == 'collection':
        if MAG_COLLECTION_MODE != 'selected':
            raise ValueError('mag_catalog.source=collection requires mag_collection selected mode')
        if CTX.enabled('mag_quality') or CTX.module('mag_catalog').get('genomes') or CTX.module('mag_catalog').get('quality_table') or CTX.config.get('inputs',{}).get('mags'):
            raise ValueError('Conflicting MAG catalog sources; collection cannot be combined with quality or external genomes')
        MAG_SELECTED = CTX.result('mag_collection','genomes')
        MAG_QUALITY = CTX.result('mag_collection','quality.tsv')
    if CTX.enabled('mag_catalog') and MAG_COLLECTION_MODE == 'candidates' and MAG_QUALITY_SOURCE == 'collection':
        if CTX.module('mag_catalog').get('genomes') or CTX.module('mag_catalog').get('quality_table') or CTX.config.get('inputs',{}).get('mags'):
            raise ValueError('Conflicting MAG catalog sources')
    if CTX.enabled('mag_catalog') and not MAG_SELECTED:
        MAG_EXTERNAL_SELECTED = mag_external_genomes('mag_catalog')
        MAG_SELECTED = CTX.work('mag', 'imported_selected', 'genomes')
        value = CTX.module('mag_catalog').get('quality_table')
        if not value:
            raise ValueError('modules.mag_catalog.quality_table is required when mag_quality is disabled')
        MAG_QUALITY = CTX.data_path(value)
    MAG_REPRESENTATIVES = CTX.mags() if any(CTX.enabled(m) for m in ('mag_catalog', 'mag_abundance', 'mag_annotation')) else None
    if CTX.enabled('mag_annotation') and not MAG_QUALITY:
        value = CTX.module('mag_annotation').get('quality_table')
        if not value:
            raise ValueError('modules.mag_annotation.quality_table is required when mag_quality is disabled')
        MAG_QUALITY = CTX.data_path(value)

    if CTX.enabled('mag_binning'):
        MAG_METHOD = CTX.module('mag_binning').get('method', 'exact_union')
        if MAG_METHOD not in ('exact_union', 'samplewise'):
            raise ValueError('mag_binning.method must be exact_union or samplewise')
        MAG_FOCUS = CTX.module('mag_binning').get('focus_sample') if MAG_METHOD == 'samplewise' else None
        MAG_COVERAGE = CTX.module('mag_binning').get('coverage_samples', []) if MAG_FOCUS else list(CTX.samples)
        if MAG_METHOD == 'samplewise' and (not MAG_FOCUS or MAG_FOCUS not in CTX.samples or not MAG_COVERAGE or len(set(MAG_COVERAGE)) != len(MAG_COVERAGE) or not set(MAG_COVERAGE) <= set(CTX.samples) or MAG_FOCUS not in MAG_COVERAGE):
            raise ValueError('samplewise requires a known focus_sample and unique coverage_samples including focus')
        if CTX.module('mag_binning').get('binners', ['metabat2', 'concoct', 'maxbin2']) != ['metabat2', 'concoct', 'maxbin2']:
            raise ValueError('The retained DAS Tool protocol requires metabat2, concoct and maxbin2 in that order')
        if not CTX.samples:
            raise ValueError('mag_binning requires samples with assemblies and paired reads')
        MAG_READS = {s: list(CTX.reads(s)) for s in CTX.samples}
        MAG_ASSEMBLIES = {s: CTX.contigs(s) for s in ([MAG_FOCUS] if MAG_FOCUS else CTX.samples)}
    else:
        MAG_READS = {s: list(CTX.reads(s)) for s in CTX.samples} if CTX.enabled('mag_abundance') else {}
        MAG_ASSEMBLIES = {}
        MAG_FOCUS = None
        MAG_COVERAGE = []
    if CTX.enabled('mag_quality'):
        MAG_PARAMETERS['checkm2_database'] = CTX.db('checkm2')
        MAG_PARAMETERS['gunc_database'] = CTX.db('gunc')
    if CTX.enabled('mag_catalog') and CTX.module('mag_catalog').get('taxonomy', True):
        MAG_PARAMETERS['gtdb_database'] = CTX.db('gtdb')
    MAG_ANNOTATION_TOOLS = CTX.module('mag_annotation').get('tools', {'eggnog': True, 'kofam': False}) if CTX.enabled('mag_annotation') else {}
    if MAG_ANNOTATION_TOOLS.get('eggnog'):
        MAG_PARAMETERS['eggnog_database'] = CTX.db('eggnog')
    if MAG_ANNOTATION_TOOLS.get('kofam'):
        MAG_PARAMETERS['kofam_profiles'] = CTX.db('kofam_profiles')
        MAG_PARAMETERS['kofam_ko_list'] = CTX.db('kofam_ko_list')
    MAG_PANELS = CTX.module('mag_annotation').get('databases', []) if CTX.enabled('mag_annotation') else []
    MAG_PARAMETERS['functional_databases'] = [{'id': k, 'path': CTX.db(k), 'enabled': True} for k in MAG_PANELS]

    # Writes the MAG module's effective inputs from controller state; runs in the controller, no tool env.
    rule mag_effective_configuration:
        output: MAG_CONFIG
        localrule: True
        run:
            Path(output[0]).parent.mkdir(parents=True, exist_ok=True)
            Path(output[0]).write_text(json.dumps({
                'parameters': MAG_PARAMETERS, 'samples': CTX.samples,
                'reads': MAG_READS, 'assemblies': MAG_ASSEMBLIES,
                'focus_sample': MAG_FOCUS, 'coverage_samples': MAG_COVERAGE,
                'candidates_genomes': MAG_CANDIDATES, 'selected_genomes': MAG_SELECTED,
                'representatives_genomes': MAG_REPRESENTATIVES,
                'quality_table': MAG_QUALITY,
                'genome_info': CTX.work('mag', 'genomeInfo.csv')}, indent=2)+'\n')

if CTX.enabled('mag_binning'):
    rule mag_reference:
        input: config=MAG_CONFIG, assemblies=list(MAG_ASSEMBLIES.values())
        output:
            fasta=CTX.work('mag', 'reference', 'contigs.fa'),
            cut=CTX.work('mag', 'reference', 'cut.fa'),
            bed=CTX.work('mag', 'reference', 'cut.bed'),
            sources=CTX.work('mag', 'reference', 'contig_sources.tsv'),
            indices=multiext(CTX.work('mag', 'reference', 'contigs.fa'), '.amb', '.ann', '.bwt', '.pac', '.sa')
        params: script=MAG_SCRIPT, root=MAG_ROOT, out=CTX.work('mag', 'reference')
        threads: 16
        resources: mem_mb=32000, runtime=240, sample_slots=1
        conda: CTX.env('mag-binning')
        log: CTX.log('mag_binning', 'shared', 'reference.log')
        shell: 'python {params.script:q} reference --config {input.config:q} --root {params.root:q} --out {params.out:q} --threads {threads} --expected {output:q} > {log:q} 2>&1'

    rule mag_mapping:
        input:
            config=MAG_CONFIG, reference=rules.mag_reference.output,
            r1=lambda wc: MAG_READS[wc.sample][0], r2=lambda wc: MAG_READS[wc.sample][1]
        output: bam=CTX.work('mag', 'mapping', '{sample}', 'reads.bam'), bai=CTX.work('mag', 'mapping', '{sample}', 'reads.bam.bai')
        params: script=MAG_SCRIPT, root=MAG_ROOT, out=lambda wc: CTX.work('mag', 'mapping', wc.sample)
        threads: 16
        resources: mem_mb=32000, runtime=1440, sample_slots=1
        conda: CTX.env('mag-binning')
        log: CTX.log('mag_binning', '{sample}', 'mapping.log')
        shell: 'python {params.script:q} mapping --config {input.config:q} --root {params.root:q} --out {params.out:q} --threads {threads} --key {wildcards.sample:q} --expected {output:q} > {log:q} 2>&1'

    rule mag_coverage:
        input:
            config=MAG_CONFIG, reference=rules.mag_reference.output,
            bams=expand(CTX.work('mag', 'mapping', '{sample}', 'reads.bam'), sample=MAG_COVERAGE),
            indices=expand(CTX.work('mag', 'mapping', '{sample}', 'reads.bam.bai'), sample=MAG_COVERAGE)
        output:
            metabat=CTX.work('mag', 'coverage', 'metabat.tsv'),
            concoct=CTX.work('mag', 'coverage', 'concoct.tsv'),
            maxbin=CTX.work('mag', 'coverage', 'maxbin_abund_list.txt'),
            matrix=CTX.work('mag', 'coverage', 'contig_coverage_matrix.tsv'),
            abund=expand(CTX.work('mag', 'coverage', '{sample}.abund'), sample=MAG_COVERAGE)
        params: script=MAG_SCRIPT, root=MAG_ROOT, out=CTX.work('mag', 'coverage')
        threads: 16
        resources: mem_mb=32000, runtime=720, sample_slots=1
        conda: CTX.env('mag-binning')
        log: CTX.log('mag_binning', 'shared', 'coverage.log')
        shell: 'python {params.script:q} coverage --config {input.config:q} --root {params.root:q} --out {params.out:q} --threads {threads} --expected {output:q} > {log:q} 2>&1'

    rule mag_binner:
        input: config=MAG_CONFIG, reference=rules.mag_reference.output, coverage=rules.mag_coverage.output
        output: CTX.work('mag', 'binning', '{binner}', 'contigs2bin.tsv')
        wildcard_constraints: binner='metabat2|concoct|maxbin2'
        params: script=MAG_SCRIPT, root=MAG_ROOT, out=lambda wc: CTX.work('mag', 'binning', wc.binner)
        threads: 16
        resources: mem_mb=64000, runtime=2880, sample_slots=1
        conda: CTX.env('mag-binning')
        log: CTX.log('mag_binning', 'shared', '{binner}.log')
        shell: 'python {params.script:q} binning --config {input.config:q} --root {params.root:q} --out {params.out:q} --threads {threads} --key {wildcards.binner:q} --expected {output:q} > {log:q} 2>&1'

    rule mag_ensemble:
        input:
            config=MAG_CONFIG, reference=rules.mag_reference.output,
            assignments=expand(CTX.work('mag', 'binning', '{binner}', 'contigs2bin.tsv'), binner=['metabat2', 'concoct', 'maxbin2'])
        output:
            genomes=directory(CTX.work('mag', 'dastool', 'bins')),
            mapping=CTX.work('mag', 'dastool', 'contig_to_bin.tsv')
        params: script=MAG_SCRIPT, root=MAG_ROOT, out=CTX.work('mag', 'dastool')
        threads: 16
        resources: mem_mb=64000, runtime=1440, sample_slots=1
        conda: CTX.env('mag-binning')
        log: CTX.log('mag_binning', 'shared', 'dastool.log')
        shell: 'python {params.script:q} dastool --config {input.config:q} --root {params.root:q} --out {params.out:q} --threads {threads} --expected {output:q} > {log:q} 2>&1'

    if CTX.module('mag_binning').get('refinem_audit', False):
        rule mag_refinem:
            input:
                config=MAG_CONFIG, reference=rules.mag_reference.output,
                genomes=rules.mag_ensemble.output.genomes,
                bams=expand(CTX.work('mag', 'mapping', '{sample}', 'reads.bam'), sample=MAG_COVERAGE),
                indices=expand(CTX.work('mag', 'mapping', '{sample}', 'reads.bam.bai'), sample=MAG_COVERAGE)
            output:
                stats=CTX.work('mag', 'refinem', 'stats', 'scaffold_stats.tsv'),
                outliers=CTX.work('mag', 'refinem', 'outliers', 'outliers.tsv')
            params: script=MAG_SCRIPT, root=MAG_ROOT, out=CTX.work('mag', 'refinem')
            threads: 16
            resources: mem_mb=64000, runtime=240, sample_slots=1
            conda: CTX.env('refinem')
            log: CTX.log('mag_binning', 'shared', 'refinem.log')
            shell: 'python {params.script:q} refinem --config {input.config:q} --root {params.root:q} --out {params.out:q} --threads {threads} --expected {output:q} > {log:q} 2>&1'
        CTX.targets.extend(list(rules.mag_refinem.output))

    rule mag_binning_delivery:
        input: genomes=rules.mag_ensemble.output.genomes, mapping=rules.mag_ensemble.output.mapping
        output: genomes=directory(CTX.result('mag_binning', 'genomes')), mapping=CTX.result('mag_binning', 'contig_to_bin.tsv')
        params: script=MAG_SCRIPT
        conda: CTX.env('core-python')
        log: CTX.log('mag_binning', 'shared', 'delivery.log')
        shell: 'python {params.script:q} publish --source {input.genomes:q} --out {output.genomes:q} > {log:q} 2>&1; cp {input.mapping:q} {output.mapping:q}'
    CTX.targets.extend(list(rules.mag_binning_delivery.output))

if CTX.enabled('mag_quality'):
    if not CTX.enabled('mag_binning') and MAG_QUALITY_SOURCE != 'collection':
        rule mag_import_candidates:
            input: MAG_EXTERNAL_CANDIDATES
            output: directory(MAG_CANDIDATES)
            params: script=MAG_SCRIPT
            conda: CTX.env('core-python')
            log: CTX.log('mag_quality', 'shared', 'import.log')
            shell: 'python {params.script:q} import --source {input:q} --out {output:q} > {log:q} 2>&1'

    rule mag_checkm2:
        input: config=MAG_CONFIG, genomes=MAG_CANDIDATES
        output: CTX.work('mag', 'checkm2', 'quality_report.tsv')
        params: script=MAG_SCRIPT, root=MAG_ROOT, out=CTX.work('mag', 'checkm2')
        threads: 8
        resources: mem_mb=32000, runtime=1440, sample_slots=1
        conda: CTX.env('checkm2')
        log: CTX.log('mag_quality', 'shared', 'checkm2.log')
        shell: 'python {params.script:q} checkm2 --config {input.config:q} --root {params.root:q} --out {params.out:q} --threads {threads} --expected {output:q} > {log:q} 2>&1'

    rule mag_gunc:
        input: config=MAG_CONFIG, genomes=MAG_CANDIDATES
        output: CTX.work('mag', 'gunc', 'gunc.tsv')
        params: script=MAG_SCRIPT, root=MAG_ROOT, out=CTX.work('mag', 'gunc')
        threads: 8
        resources: mem_mb=32000, runtime=1440, sample_slots=1
        conda: CTX.env('gunc')
        log: CTX.log('mag_quality', 'shared', 'gunc.log')
        shell: 'python {params.script:q} gunc --config {input.config:q} --root {params.root:q} --out {params.out:q} --threads {threads} --expected {output:q} > {log:q} 2>&1'

    rule mag_select:
        input: config=MAG_CONFIG, checkm=rules.mag_checkm2.output, gunc=rules.mag_gunc.output, genomes=MAG_CANDIDATES, audit=list(rules.mag_refinem.output) if CTX.enabled('mag_binning') and CTX.module('mag_binning').get('refinem_audit', False) else []
        output: genomes=directory(CTX.work('mag', 'select', 'bins')), quality=CTX.work('mag', 'select', 'mag_quality.tsv'), info=CTX.work('mag', 'select', 'genomeInfo.csv'), status=CTX.work('mag', 'select', 'status.json')
        params: script=MAG_SCRIPT, root=MAG_ROOT, out=CTX.work('mag', 'select')
        conda: CTX.env('core-python')
        log: CTX.log('mag_quality', 'shared', 'selection.log')
        shell: 'python {params.script:q} select --config {input.config:q} --root {params.root:q} --out {params.out:q} --expected {output:q} > {log:q} 2>&1'

    rule mag_quality_delivery:
        input: quality=rules.mag_select.output.quality, status=rules.mag_select.output.status, genomes=rules.mag_select.output.genomes
        output: quality=MAG_QUALITY, status=CTX.result('mag_quality', 'status.json'), genomes=directory(CTX.result('mag_quality', 'genomes'))
        params: script=MAG_SCRIPT
        conda: CTX.env('core-python')
        log: CTX.log('mag_quality', 'shared', 'delivery.log')
        shell: 'python {params.script:q} publish --source {input.genomes:q} --out {output.genomes:q} > {log:q} 2>&1; cp {input.quality:q} {output.quality:q}; cp {input.status:q} {output.status:q}'
    CTX.targets.extend(list(rules.mag_quality_delivery.output))

if CTX.enabled('mag_catalog'):
    if not CTX.enabled('mag_quality') and MAG_CATALOG_SOURCE != 'collection':
        rule mag_import_selected:
            input: MAG_EXTERNAL_SELECTED
            output: directory(MAG_SELECTED)
            params: script=MAG_SCRIPT
            conda: CTX.env('core-python')
            log: CTX.log('mag_catalog', 'shared', 'import.log')
            shell: 'python {params.script:q} import --source {input:q} --out {output:q} > {log:q} 2>&1'

    rule mag_genome_info:
        input: genomes=MAG_SELECTED, quality=MAG_QUALITY
        output: CTX.work('mag', 'genomeInfo.csv')
        params: script=MAG_SCRIPT
        conda: CTX.env('core-python')
        log: CTX.log('mag_catalog', 'shared', 'genome-info.log')
        shell: 'python {params.script:q} genome-info --source {input.genomes:q} --quality-table {input.quality:q} --out {output:q} > {log:q} 2>&1'

    rule mag_dereplicate:
        input: config=MAG_CONFIG, genomes=MAG_SELECTED, info=rules.mag_genome_info.output
        output: genomes=directory(CTX.work('mag', 'drep', 'dereplicated_genomes')), mapping=CTX.work('mag', 'drep', 'candidate_to_representative.tsv'), status=CTX.work('mag', 'drep', 'status.json')
        params: script=MAG_SCRIPT, root=MAG_ROOT, out=CTX.work('mag', 'drep')
        threads: 8
        resources: mem_mb=64000, runtime=2880, sample_slots=1
        conda: CTX.env('drep')
        log: CTX.log('mag_catalog', 'shared', 'drep.log')
        shell: 'python {params.script:q} drep --config {input.config:q} --root {params.root:q} --out {params.out:q} --threads {threads} --expected {output:q} > {log:q} 2>&1'

    rule mag_catalog_delivery:
        input: genomes=rules.mag_dereplicate.output.genomes, mapping=rules.mag_dereplicate.output.mapping
        output: genomes=directory(MAG_REPRESENTATIVES), mapping=CTX.result('mag_catalog', 'candidate_to_representative.tsv')
        params: script=MAG_SCRIPT
        conda: CTX.env('core-python')
        log: CTX.log('mag_catalog', 'shared', 'delivery.log')
        shell: 'python {params.script:q} publish --source {input.genomes:q} --out {output.genomes:q} --mapping {input.mapping:q} > {log:q} 2>&1'
    CTX.targets.extend(list(rules.mag_catalog_delivery.output))
    if MAG_COLLECTION_MODE == 'candidates' and MAG_QUALITY_SOURCE == 'collection':
        rule mag_candidate_promotion:
            input:
                sources=rules.mag_collect_candidates.output.mapping,
                contigs=rules.mag_collect_candidates.output.contigs,
                quality=rules.mag_select.output.quality,
                membership=rules.mag_dereplicate.output.mapping
            output:
                mapping=CTX.result('mag_catalog','candidate_to_representative_all.tsv'),
                contigs=CTX.result('mag_catalog','candidate_contig_to_bin.tsv'),
                candidate_quality=CTX.result('mag_catalog','candidate_quality.tsv'),
                representative_quality=CTX.result('mag_catalog','mag_quality.tsv'),
                representative_contigs=CTX.result('mag_catalog','contig_to_bin.tsv'),
                provenance=CTX.result('mag_catalog','candidate_promotion.provenance.json')
            params: script=CTX.script('mag/promotion.py')
            conda: CTX.env('core-python')
            log: CTX.log('mag_catalog','shared','candidate-promotion.log')
            shell: 'python {params.script:q} --sources {input.sources:q} --contigs {input.contigs:q} --quality {input.quality:q} --membership {input.membership:q} --mapping-out {output.mapping:q} --contigs-out {output.contigs:q} --candidate-quality-out {output.candidate_quality:q} --representative-quality-out {output.representative_quality:q} --representative-contigs-out {output.representative_contigs:q} --provenance-out {output.provenance:q} > {log:q} 2>&1'
        CTX.targets.extend(list(rules.mag_candidate_promotion.output))

    if CTX.module('mag_catalog').get('taxonomy', True):
        rule mag_taxonomy:
            input: config=MAG_CONFIG, genomes=MAG_REPRESENTATIVES
            output: CTX.result('mag_catalog', 'taxonomy', 'mag_taxonomy.tsv')
            params: script=MAG_SCRIPT, root=MAG_ROOT, out=CTX.result('mag_catalog', 'taxonomy')
            threads: 8
            resources: mem_mb=64000, runtime=2880, sample_slots=1
            conda: CTX.env('gtdbtk')
            log: CTX.log('mag_catalog', 'shared', 'taxonomy.log')
            shell: 'python {params.script:q} taxonomy --config {input.config:q} --root {params.root:q} --out {params.out:q} --threads {threads} --expected {output:q} > {log:q} 2>&1'
        CTX.targets.extend(list(rules.mag_taxonomy.output))

if CTX.enabled('mag_abundance'):
    if not CTX.samples:
        raise ValueError('mag_abundance requires samples with paired reads')
    MAG_ABUNDANCE_METHODS = CTX.module('mag_abundance').get('methods', ['relative_abundance', 'mean', 'covered_fraction'])
    if not MAG_ABUNDANCE_METHODS or not set(MAG_ABUNDANCE_METHODS) <= {'relative_abundance', 'mean', 'covered_fraction'}:
        raise ValueError('mag_abundance.methods must select supported native metrics')
    rule mag_abundance_sample:
        input: config=MAG_CONFIG, genomes=MAG_REPRESENTATIVES, r1=lambda wc: MAG_READS[wc.sample][0], r2=lambda wc: MAG_READS[wc.sample][1]
        output: CTX.result('mag_abundance', '{sample}', 'abundance.tsv')
        params: script=MAG_SCRIPT, root=MAG_ROOT, out=lambda wc: CTX.result('mag_abundance', wc.sample)
        threads: 8
        resources: mem_mb=32000, runtime=1440, sample_slots=1
        conda: CTX.env('coverm')
        log: CTX.log('mag_abundance', '{sample}', 'coverm.log')
        shell: 'python {params.script:q} abundance --config {input.config:q} --root {params.root:q} --out {params.out:q} --threads {threads} --key {wildcards.sample:q} --expected {output:q} > {log:q} 2>&1'
    CTX.targets.extend(expand(CTX.result('mag_abundance', '{sample}', 'abundance.tsv'), sample=CTX.samples))

if CTX.enabled('mag_annotation'):
    rule mag_genes:
        input: config=MAG_CONFIG, genomes=MAG_REPRESENTATIVES, quality=MAG_QUALITY
        output: proteins=CTX.work('mag', 'orfs', 'proteins.faa'), mapping=CTX.work('mag', 'orfs', 'protein_to_mag.tsv'), status=CTX.work('mag', 'orfs', 'orf_status.tsv')
        params: script=MAG_SCRIPT, root=MAG_ROOT, out=CTX.work('mag', 'orfs')
        conda: CTX.env('prodigal')
        log: CTX.log('mag_annotation', 'shared', 'prodigal.log')
        shell: 'python {params.script:q} orfs --config {input.config:q} --root {params.root:q} --out {params.out:q} --expected {output:q} > {log:q} 2>&1'
    rule mag_gene_delivery:
        input: proteins=rules.mag_genes.output.proteins, mapping=rules.mag_genes.output.mapping, status=rules.mag_genes.output.status
        output: proteins=CTX.result('mag_annotation', 'proteins.faa'), mapping=CTX.result('mag_annotation', 'protein_to_mag.tsv'), status=CTX.result('mag_annotation', 'orf_status.tsv')
        conda: CTX.env('core-python')
        log: CTX.log('mag_annotation', 'shared', 'gene-delivery.log')
        shell: 'cp {input.proteins:q} {output.proteins:q}; cp {input.mapping:q} {output.mapping:q}; cp {input.status:q} {output.status:q}; echo completed > {log:q}'
    CTX.targets.extend(list(rules.mag_gene_delivery.output))

    if MAG_ANNOTATION_TOOLS.get('eggnog'):
        rule mag_eggnog:
            input: config=MAG_CONFIG, proteins=rules.mag_genes.output.proteins
            output: CTX.result('mag_annotation', 'eggnog', 'mag.emapper.annotations')
            params: script=MAG_SCRIPT, root=MAG_ROOT, out=CTX.result('mag_annotation', 'eggnog')
            threads: 8
            resources: mem_mb=32000, runtime=1440, sample_slots=1
            conda: CTX.env('eggnog')
            log: CTX.log('mag_annotation', 'shared', 'eggnog.log')
            shell: 'python {params.script:q} eggnog --config {input.config:q} --root {params.root:q} --out {params.out:q} --threads {threads} --expected {output:q} > {log:q} 2>&1'
        CTX.targets.extend(list(rules.mag_eggnog.output))

    if MAG_ANNOTATION_TOOLS.get('kofam'):
        rule mag_kofam:
            input: config=MAG_CONFIG, proteins=rules.mag_genes.output.proteins
            output: CTX.result('mag_annotation', 'kofam', 'kofam.tsv')
            params: script=MAG_SCRIPT, root=MAG_ROOT, out=CTX.result('mag_annotation', 'kofam')
            threads: 8
            resources: mem_mb=16000, runtime=720, sample_slots=1
            conda: CTX.env('kofam')
            log: CTX.log('mag_annotation', 'shared', 'kofam.log')
            shell: 'python {params.script:q} kofam --config {input.config:q} --root {params.root:q} --out {params.out:q} --threads {threads} --expected {output:q} > {log:q} 2>&1'
        CTX.targets.extend(list(rules.mag_kofam.output))

    if MAG_PANELS:
        rule mag_functional_panel:
            input: config=MAG_CONFIG, proteins=rules.mag_genes.output.proteins
            output: CTX.result('mag_annotation', 'panels', '{panel}', 'hits.tsv')
            wildcard_constraints: panel='|'.join(MAG_PANELS)
            params: script=MAG_SCRIPT, root=MAG_ROOT, out=lambda wc: CTX.result('mag_annotation', 'panels', wc.panel)
            threads: 8
            resources: mem_mb=16000, runtime=720, sample_slots=1
            conda: CTX.env('diamond')
            log: CTX.log('mag_annotation', 'shared', '{panel}.log')
            shell: 'python {params.script:q} panel --config {input.config:q} --root {params.root:q} --out {params.out:q} --threads {threads} --key {wildcards.panel:q} --expected {output:q} > {log:q} 2>&1'
        CTX.targets.extend(expand(CTX.result('mag_annotation', 'panels', '{panel}', 'hits.tsv'), panel=MAG_PANELS))

if CTX.enabled('mag_abundance'):
    _mag_abundance_paths = expand(CTX.result('mag_abundance', '{sample}', 'abundance.tsv'), sample=CTX.samples)
    rule mag_abundance_long:
        input: _mag_abundance_paths
        output: table=CTX.result('mag_abundance','mag_abundance.tsv'), provenance=CTX.result('mag_abundance','mag_abundance.provenance.json')
        params: script=CTX.script('integration/mag_deliver.py'), inputs=json.dumps({'paths':_mag_abundance_paths})
        conda: CTX.env('core-python')
        log: CTX.log('mag_abundance','shared','long.log')
        shell: 'python {params.script:q} abundance --inputs {params.inputs:q} --output {output.table:q} --provenance {output.provenance:q} > {log:q} 2>&1'
    CTX.targets.extend(list(rules.mag_abundance_long.output))

if CTX.enabled('mag_annotation'):
    _mag_function_sources={'panels':{x:CTX.result('mag_annotation','panels',x,'hits.tsv') for x in MAG_PANELS}}
    if MAG_ANNOTATION_TOOLS.get('eggnog'): _mag_function_sources['eggnog']=CTX.result('mag_annotation','eggnog','mag.emapper.annotations')
    if MAG_ANNOTATION_TOOLS.get('kofam'): _mag_function_sources['kofam']=CTX.result('mag_annotation','kofam','kofam.tsv')
    _mag_function_inputs=list(_mag_function_sources['panels'].values())+[_mag_function_sources[k] for k in ('eggnog','kofam') if k in _mag_function_sources]
    rule mag_function_long:
        input: mapping=rules.mag_genes.output.mapping, status=rules.mag_genes.output.status, annotations=_mag_function_inputs
        output: table=CTX.result('mag_annotation','mag_function.tsv'), provenance=CTX.result('mag_annotation','mag_function.provenance.json')
        params: script=CTX.script('integration/mag_deliver.py'), inputs=json.dumps({'mapping':CTX.work('mag','orfs','protein_to_mag.tsv'),'sources':_mag_function_sources})
        conda: CTX.env('core-python')
        log: CTX.log('mag_annotation','shared','function-long.log')
        shell: 'python {params.script:q} functions --inputs {params.inputs:q} --output {output.table:q} --provenance {output.provenance:q} > {log:q} 2>&1'
    CTX.targets.extend(list(rules.mag_function_long.output))
