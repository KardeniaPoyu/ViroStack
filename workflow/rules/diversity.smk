"""Design-free descriptive diversity of the viral catalog from one abundance matrix."""


def diversity_settings(settings):
    """Validated copy of the module settings; explicit values only, no defaults here."""
    policy = settings['policy']
    axes = settings['pcoa_axes']
    permutations = settings['accumulation_permutations']
    seed = settings['accumulation_seed']
    thresholds = settings['core_prevalence_thresholds']
    if policy not in ('breadth_filtered', 'primary', 'strict'):
        raise ValueError('viral_diversity.policy must be breadth_filtered, primary or strict')
    if type(axes) is not int or axes < 1:
        raise ValueError('viral_diversity.pcoa_axes must be a positive integer')
    if type(permutations) is not int or permutations < 1:
        raise ValueError('viral_diversity.accumulation_permutations must be a positive integer')
    if type(seed) is not int or seed < 0:
        raise ValueError('viral_diversity.accumulation_seed must be a non-negative integer')
    valid = isinstance(thresholds, list) and thresholds and len(set(thresholds)) == len(thresholds)
    if not valid or any(type(t) not in (int, float) or not 0 < t <= 1 for t in thresholds):
        raise ValueError('viral_diversity.core_prevalence_thresholds must be distinct numbers in (0, 1]')
    return policy, axes, permutations, seed, ','.join(str(t) for t in thresholds)


def diversity_abundance(settings, policy):
    """Explicit matrix first, otherwise the enabled viral_abundance matrix of the chosen policy."""
    if settings['abundance']:
        return CTX.data_path(settings['abundance'])
    if CTX.enabled('viral_abundance'):
        return CTX.viral_abundance('tpm', policy)
    raise ValueError('viral_diversity requires viral_abundance or an explicit abundance matrix')


if CTX.enabled('viral_diversity'):
    DIVERSITY_SETTINGS = CTX.module('viral_diversity')
    DIVERSITY_POLICY, DIVERSITY_AXES, DIVERSITY_PERMUTATIONS, DIVERSITY_SEED, DIVERSITY_THRESHOLDS = (
        diversity_settings(DIVERSITY_SETTINGS)
    )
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
            accumulation=CTX.result('viral_diversity', 'accumulation.tsv'),
            richness=CTX.result('viral_diversity', 'richness_estimates.tsv'),
            beta_sorensen=CTX.result('viral_diversity', 'beta_sorensen.tsv'),
            beta_turnover=CTX.result('viral_diversity', 'beta_turnover.tsv'),
            beta_nestedness=CTX.result('viral_diversity', 'beta_nestedness.tsv'),
            beta_multisite=CTX.result('viral_diversity', 'beta_multisite.tsv'),
            prevalence=CTX.result('viral_diversity', 'prevalence.tsv'),
            core=CTX.result('viral_diversity', 'core_votus.tsv'),
            core_summary=CTX.result('viral_diversity', 'core_summary.tsv'),
            status=CTX.result('viral_diversity', 'status.json')
        params:
            script=CTX.script('diversity/compute.py'),
            policy=DIVERSITY_RECORDED_POLICY,
            axes=DIVERSITY_AXES,
            permutations=DIVERSITY_PERMUTATIONS,
            seed=DIVERSITY_SEED,
            thresholds=DIVERSITY_THRESHOLDS,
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
            '--accumulation-permutations {params.permutations} '
            '--accumulation-seed {params.seed} '
            '--core-thresholds {params.thresholds:q} '
            '--outdir {params.outdir:q} '
            '> {log:q} 2>&1'

    CTX.targets.extend(list(rules.viral_diversity.output))
