"""Design-free descriptive diversity of the viral catalog from one abundance matrix."""

import json
import shlex

if CTX.enabled("viral_diversity"):
    DIVERSITY_SETTINGS = CTX.module("viral_diversity")
    DIVERSITY_POLICY, DIVERSITY_AXES, DIVERSITY_PERMUTATIONS, DIVERSITY_SEED, DIVERSITY_THRESHOLDS = (
        CTX.diversity_settings(DIVERSITY_SETTINGS)
    )
    DIVERSITY_MATRIX, DIVERSITY_RECORDED_POLICY, DIVERSITY_BUNDLE = CTX.diversity_abundance(
        DIVERSITY_SETTINGS, DIVERSITY_POLICY
    )
    DIVERSITY_ARGS = (
        "--abundance-set " + shlex.quote(json.dumps(DIVERSITY_BUNDLE, sort_keys=True)) + " "
        if DIVERSITY_BUNDLE
        else ""
    )

    rule viral_diversity:
        input:
            members=[path for role, path in DIVERSITY_BUNDLE.items() if role != "tpm"],
            abundance=DIVERSITY_MATRIX,
        output:
            alpha=CTX.result("viral_diversity", "alpha.tsv"),
            bray_curtis=CTX.result("viral_diversity", "bray_curtis.tsv"),
            scores=CTX.result("viral_diversity", "pcoa_scores.tsv"),
            eigenvalues=CTX.result("viral_diversity", "pcoa_eigenvalues.tsv"),
            accumulation=CTX.result("viral_diversity", "accumulation.tsv"),
            richness=CTX.result("viral_diversity", "richness_estimates.tsv"),
            beta_sorensen=CTX.result("viral_diversity", "beta_sorensen.tsv"),
            beta_turnover=CTX.result("viral_diversity", "beta_turnover.tsv"),
            beta_nestedness=CTX.result("viral_diversity", "beta_nestedness.tsv"),
            beta_multisite=CTX.result("viral_diversity", "beta_multisite.tsv"),
            prevalence=CTX.result("viral_diversity", "prevalence.tsv"),
            core=CTX.result("viral_diversity", "core_votus.tsv"),
            core_summary=CTX.result("viral_diversity", "core_summary.tsv"),
            status=CTX.result("viral_diversity", "status.json"),
        log:
            CTX.log("viral_diversity", "shared", "diversity.log"),
        benchmark:
            CTX.log("viral_diversity", "shared", "diversity.benchmark.tsv")
        conda:
            CTX.env("core-python")
        threads: 1
        resources:
            mem_mb=8000,
            runtime=60,
            sample_slots=1,
        params:
            script=str(CTX.repo / "modules/viral_diversity/scripts/compute.py"),
            policy=DIVERSITY_RECORDED_POLICY,
            bundle=DIVERSITY_ARGS,
            axes=DIVERSITY_AXES,
            permutations=DIVERSITY_PERMUTATIONS,
            seed=DIVERSITY_SEED,
            thresholds=DIVERSITY_THRESHOLDS,
            outdir=CTX.result("viral_diversity"),
        shell:
            "python {params.script:q} "
            "--abundance {input.abundance:q} "
            "--policy {params.policy:q} "
            "{params.bundle}"
            "--pcoa-axes {params.axes} "
            "--accumulation-permutations {params.permutations} "
            "--accumulation-seed {params.seed} "
            "--core-thresholds {params.thresholds:q} "
            "--outdir {params.outdir:q} "
            "> {log:q} 2>&1"

    CTX.targets.extend(list(rules.viral_diversity.output))
