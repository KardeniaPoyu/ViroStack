"""Design-free descriptive diversity of the viral catalog from one abundance matrix."""


def diversity_settings(settings):
    """Validated copy of the module settings; explicit values only, no defaults here."""
    policy = settings['policy']
    axes = settings['pcoa_axes']
    if policy not in ('primary', 'strict'):
        raise ValueError('viral_diversity.policy must be primary or strict')
    if type(axes) is not int or axes < 1:
        raise ValueError('viral_diversity.pcoa_axes must be a positive integer')
    return policy, axes


def diversity_abundance(settings, policy):
    """Explicit matrix first, otherwise the enabled viral_abundance matrix of the chosen policy."""
    if settings['abundance']:
        return CTX.data_path(settings['abundance'])
    if CTX.enabled('viral_abundance'):
        name = 'votu_tpm.tsv' if policy == 'primary' else 'strict_votu_tpm.tsv'
        return CTX.result('viral_abundance', name)
    raise ValueError('viral_diversity requires viral_abundance or an explicit abundance matrix')


if CTX.enabled('viral_diversity'):
    DIVERSITY_SETTINGS = CTX.module('viral_diversity')
    DIVERSITY_POLICY, DIVERSITY_AXES = diversity_settings(DIVERSITY_SETTINGS)
    DIVERSITY_MATRIX = diversity_abundance(DIVERSITY_SETTINGS, DIVERSITY_POLICY)
    DIVERSITY_RECORDED_POLICY = 'explicit' if DIVERSITY_SETTINGS['abundance'] else DIVERSITY_POLICY

    rule viral_diversity:
        input:
            abundance=DIVERSITY_MATRIX
        output:
            alpha=CTX.result('viral_diversity', 'alpha.tsv'),
            bray_curtis=CTX.result('viral_diversity', 'bray_curtis.tsv'),
            scores=CTX.result('viral_diversity', 'pcoa_scores.tsv'),
            eigenvalues=CTX.result('viral_diversity', 'pcoa_eigenvalues.tsv'),
            status=CTX.result('viral_diversity', 'status.json')
        params:
            script=CTX.script('diversity/compute.py'),
            policy=DIVERSITY_RECORDED_POLICY,
            axes=DIVERSITY_AXES,
            outdir=CTX.result('viral_diversity')
        threads: 1
        resources:
            mem_mb=8000,
            runtime=60,
            sample_slots=1
        conda:
            CTX.env('core-python')
        log:
            CTX.log('viral_diversity', 'shared', 'diversity.log')
        shell:
            'python {params.script:q} '
            '--abundance {input.abundance:q} '
            '--policy {params.policy:q} '
            '--pcoa-axes {params.axes} '
            '--outdir {params.outdir:q} '
            '> {log:q} 2>&1'

    CTX.targets.extend(list(rules.viral_diversity.output))
