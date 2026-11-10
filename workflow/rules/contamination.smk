"""Per-vOTU likely-bacterial / plasmid-like flags from geNomAD scores and ribosomal-protein genes."""


def contamination_genomad(settings):
    """Explicit classification first, else viral_annotation's geNomAD output, else None."""
    if settings['genomad_classification']:
        return CTX.data_path(settings['genomad_classification'])
    if CTX.enabled('viral_annotation') and CTX.module('viral_annotation')['tools']['genomad']:
        return CTX.result('viral_annotation', 'genomad', 'classification.tsv')
    return None


def contamination_settings(settings):
    """Validated thresholds; explicit values only, no defaults here."""
    minimum = settings['min_ribosomal_protein_genes']
    columns = settings['ribosomal_protein_columns']
    pattern = settings['ribosomal_protein_pattern']
    if type(minimum) is not int or minimum < 1:
        raise ValueError('contamination_flags.min_ribosomal_protein_genes must be a positive integer')
    if not isinstance(columns, list) or not columns or not all(isinstance(c, str) and c for c in columns):
        raise ValueError('contamination_flags.ribosomal_protein_columns must list DRAM-v column names')
    if not isinstance(pattern, str) or not pattern:
        raise ValueError('contamination_flags.ribosomal_protein_pattern must be a nonempty expression')
    return minimum, columns, pattern


if CTX.enabled('contamination_flags'):
    CONTAMINATION_SETTINGS = CTX.module('contamination_flags')
    CONTAMINATION_MINIMUM, CONTAMINATION_COLUMNS, CONTAMINATION_PATTERN = contamination_settings(
        CONTAMINATION_SETTINGS
    )
    CONTAMINATION_GENOMAD = contamination_genomad(CONTAMINATION_SETTINGS)
    CONTAMINATION_DRAMV = CTX.dramv_annotations() if CTX.dramv_native() is not None else None
    if CONTAMINATION_GENOMAD is None and CONTAMINATION_DRAMV is None:
        raise ValueError(
            'contamination_flags needs geNomAD (viral_annotation or genomad_classification) '
            'or a DRAM-v table; with neither, no criterion can be evaluated'
        )

    rule contamination_flags:
        input:
            catalog=CTX.catalog(),
            genomad=[CONTAMINATION_GENOMAD] if CONTAMINATION_GENOMAD else [],
            dramv=[CONTAMINATION_DRAMV] if CONTAMINATION_DRAMV else []
        output:
            flags=CTX.result('contamination_flags', 'votu_flags.tsv'),
            status=CTX.result('contamination_flags', 'status.json')
        params:
            script=CTX.script('contamination/flags.py'),
            genomad=CONTAMINATION_GENOMAD or '',
            dramv=CONTAMINATION_DRAMV or '',
            minimum=CONTAMINATION_MINIMUM,
            pattern=CONTAMINATION_PATTERN,
            columns=CONTAMINATION_COLUMNS,
            outdir=CTX.result('contamination_flags')
        threads: 1
        resources:
            mem_mb=4000,
            runtime=60
        conda:
            CTX.env('core-python')
        log:
            CTX.log('contamination_flags', 'shared', 'flags.log')
        shell:
            'python {params.script:q} '
            '--catalog {input.catalog:q} '
            '--genomad={params.genomad:q} '
            '--dramv={params.dramv:q} '
            '--min-ribosomal-genes {params.minimum} '
            '--ribosomal-pattern {params.pattern:q} '
            '--ribosomal-columns {params.columns:q} '
            '--outdir {params.outdir:q} '
            '> {log:q} 2>&1'

    CTX.targets.extend(list(rules.contamination_flags.output))
