---
description: "Paths of the result files relative to the run directory, which module produces each, and where to look first."
---
# Where are my results?

All paths are relative to the run directory (`run.directory` in the config, for a project made by `init`: `PROJECT/runs/run-001`). A file exists only if its module is enabled and finished; check `results/<module>/status.json` (or `pipeline.py status --run RUN --json`) before concluding that something is absent. Meaning and evidence limits of each product: [results](results.md) and the [module guide](../modules/README.md).

`<sample>` is a sample ID from `samples.tsv`; `<tool>` is one of the selected annotation tools.

Columns, keys, units and denominators of the main tables, and how they join: [data dictionary](data-dictionary.md). A methods draft, the software versions and the citations of a run: `python scripts/pipeline.py methods --run RUN`. Read-only checks of what the products support (flagged vOTUs, provirus reads, read proportions, unclassified share, sample count), with suggested wording: `python scripts/pipeline.py audit --run RUN` (writes `PROJECT/audit/RUN_NAME/`; TPM shares come from the run's own default abundance policy, named in the evidence as `tpm_policy`). In a run made by `extend --from-run` that reused viral_abundance, `audit`, `compare`, `export`, `methods` and `scripts/acceptance.py` read the source run's abundance set (the default policy that run recorded, the matrices the new run's consumers were bound to): the audit names it in `tpm_reused_from` and `reused_from`, `compare.json` in `abundance_reused_from`, the package copies its tables with their path relative to the run (`../SOURCE/results/viral_abundance/...`) in `supplementary/manifest.tsv`, and the methods draft describes the source run's abundance method and names that run. A submission package (methods, database table with receipts, audit, product tables with a SHA-256 manifest, data-availability stub): `python scripts/pipeline.py export --run RUN` (writes `PROJECT/export/RUN_NAME/`; no deposit tables yet; `export_manifest.tsv` lists every file of the package with its SHA-256, and the folder holds exactly those: an empty folder, or one holding an earlier unchanged package, which is replaced, is accepted, any other is refused, `EXP001`; a product table that no longer matches the run's completed-product receipt is refused, `EXP002`). RO-Crate metadata of a run: `python scripts/pipeline.py crate --run RUN` (`PROJECT/crate/RUN_NAME/ro-crate-metadata.json`; `--license` names the licence of the results; the official validator's required checks pass on a test record, no real run checked yet). Wording in a draft that is stronger than the claims allow: `python scripts/pipeline.py claims --text DRAFT.md`. Sensitivity of the headline results to one setting: `python scripts/pipeline.py sensitivity --config CONFIG --set MODULE.KEY=VALUE --run DIR` writes a variant configuration (reuse the unaffected products with `extend --from-run`), and `python scripts/pipeline.py compare --run A --run B --output DIR` compares the two finished runs, each through its own default abundance policy (`abundance_policy` in `compare.json`; a run whose configuration names none is read as `breadth_filtered`, and one without a recorded configuration, or with viral_abundance neither enabled nor reused through `extend`, is refused, `SEN003`) (`compare.json` lists under `samples` how many samples each statistic used; a sample with zero total abundance has `NA` Shannon and is left out of the mean). vOTUs are matched by the SHA-256 of their representative sequence (`catalog` names each FASTA: the run's own `representatives.fna` or its imported `inputs.viral_catalog`), never by name (`SEN005`). `diversity` names each run's `alpha.tsv`, the matrix it was computed from and that matrix's policy (`viral_diversity.policy` may differ from the default abundance policy). `sample_sets` gives the samples of each run, how many they share and which samples enter the statistics. The default uses all samples. Add `--samples shared` to restrict the TPM rankings, Shannon means and retained-vOTU sample tables to common sample IDs. `shared_votus_with_mean_tpm` counts shared sequences with a measured mean in both runs. An undefined statistic is `null` with its reason in `not_computed` (`no_shared_samples`, `both_sets_empty`, `fewer_than_3_shared_votus`, `no_rank_variance`; see [undefined statistics](data-dictionary.md#undefined-statistics-decision-b5-d6)). A missing table is an error (`SEN004`); a header-only matrix is an empty catalog.

An export uses the run's frozen module manifests to select supplementary files, including
contributed modules that are absent from the current checkout. It checks each selected file
against the run's completed-product receipt before copying it.

## Viral sequences and catalog

| I want | File | Produced by module | More |
|---|---|---|---|
| The vOTU representative sequences (one per cluster) | `results/viral_catalog/representatives.fna` | `viral_catalog` | [modules](../modules/README.md) |
| Which sequences belong to which vOTU | `results/viral_catalog/membership.tsv` (`representative_id`, `member_id`); `results/viral_catalog/clusters.tsv` is the raw ANI cluster list | `viral_catalog` | [modules](../modules/README.md) |
| Per sequence pair: counted alignment columns, identity, coverage and whether another HSP order would change the pair's outcome (order-sensitive); whether such pairs change any vOTU is in `status.json` `pair_ani.order_sensitive_clustering` | `results/viral_catalog/pair_ani_audit.tsv` (with `ani_method: unique_columns`) | `viral_catalog` | [data dictionary](data-dictionary.md) |
| Where every catalog input sequence came from (sample, original ID, length, SHA256) | `results/viral_catalog/members.tsv` | `viral_catalog` | [modules](../modules/README.md) |
| Raw viral candidates of one sample, and which tool found each | `results/viral_detection/<sample>/candidates.fna`, `sources.tsv` | `viral_detection` | [modules](../modules/README.md) |
| Candidates passing quality tiers (community / genome-quality / uncertain) | `results/viral_quality/<sample>/community.fna`, `genome_quality.fna`, `uncertain.fna`; reasons in `decisions.tsv` | `viral_quality` | [modules](../modules/README.md) |

## Quality

| I want | File | Produced by module | More |
|---|---|---|---|
| CheckV quality of each sample's candidates (first pass, one row per candidate); of every viral region CheckV cut from a candidate (second CheckV pass, header-only without proviruses); the row each final candidate's decision read | `results/viral_quality/<sample>/quality_summary.tsv`; `region_quality_summary.tsv`; `decisions.tsv` | `viral_quality` | [data dictionary](data-dictionary.md) |
| CheckV quality of the final representatives (separate assessment) | `results/catalog_quality/quality_summary.tsv`, `complete_genomes.tsv`, `contamination.tsv` | `catalog_quality` (optional, not in the recipe) | [modules](../modules/README.md) |
| Assembly, QC, detection and quality counts per sample | `results/sample_summary/qc.tsv`, `assembly.tsv`, `candidate_support.tsv`, `viral_quality.tsv`, `catalog.tsv` | `sample_summary` (optional) | [results](results.md) |
| QC read statistics of one sample | `results/qc/<sample>/fastp.json`, `fastp.html` | `qc` | [results](results.md) |

## Abundance and diversity

Matrices are vOTU rows by sample columns, with the same file names for every policy, and every policy writes its own folder. The default policy, CoverM `primary` (the paper's production Stage 2 method: identity 90%, aligned 75%, MAPQ 0, breadth 75%), writes them to `results/viral_abundance/coverm_primary/`; this is what `result_summary`, `amg_evidence`, `functional_summary` and `viral_diversity` read. `breadth_filtered` (samtools; a pair counts only where the `coverage` percent of the reference is at least `min_reference_coverage_percent`, 90) is always computed and writes to `results/viral_abundance/breadth_filtered/`; CoverM `strict` (95% identity, MAPQ 10, 90% breadth) writes to `coverm_strict/` when listed in `coverm_policies`. The run's default policy is also copied to `results/viral_abundance/` itself (counts, TPM, RPKM, mean depth, breadth table and sample summary, same bytes), and `status.json` there names the policy and its folder; in runs of releases before this layout (decision B4-D5) those unprefixed names held `breadth_filtered` whatever the default. Every policy counts each read once, through its primary alignment. The policies' TPM and RPKM have different denominators ([data dictionary](data-dictionary.md)). Values are DNA abundance, not expression.

| I want | File | Produced by module | More |
|---|---|---|---|
| vOTU abundance, TPM (the run's default policy) | `results/viral_abundance/votu_tpm.tsv` (a copy; `status.json` beside it names the policy), or in the policy's folder: `coverm_primary/votu_tpm.tsv`, `breadth_filtered/votu_tpm.tsv`, `coverm_strict/votu_tpm.tsv` | `viral_abundance` | [modules](../modules/README.md) |
| Read counts after breadth filtering | `votu_counts_breadth_filtered.tsv` in the policy's folder | `viral_abundance` | [modules](../modules/README.md) |
| Other matrices: RPKM, mean depth, breadth | `votu_rpkm.tsv`, `votu_mean_depth.tsv`, `votu_reference_breadth_fraction.tsv` (CoverM policies) or `votu_reference_breadth_percent.tsv` (`breadth_filtered`) in the policy's folder | `viral_abundance` | [modules](../modules/README.md) |
| Mapped reads per sample; reads before the breadth floor (audit only) | `sample_mapping_summary.tsv` in the policy's folder; `breadth_filtered/unfiltered/votu_raw_mapped_reads.tsv` | `viral_abundance` | [modules](../modules/README.md) |
| How much the two CoverM policies differ (only when both are listed) | `results/viral_abundance/mapping_policy_sensitivity.tsv` | `viral_abundance` | [modules](../modules/README.md) |
| Alpha diversity per sample | `results/viral_diversity/alpha.tsv` | `viral_diversity` (optional) | [modules](../modules/README.md) |
| Bray-Curtis distances, PCoA coordinates and eigenvalues | `results/viral_diversity/bray_curtis.tsv`, `pcoa_scores.tsv`, `pcoa_eigenvalues.tsv` | `viral_diversity` (optional) | [modules](../modules/README.md) |
| vOTU accumulation curve and Chao2 / Jackknife richness estimates | `results/viral_diversity/accumulation.tsv`, `richness_estimates.tsv` | `viral_diversity` (optional) | [modules](../modules/README.md) |
| Sorensen dissimilarity partitioned into turnover and nestedness (pairwise matrices and multi-site totals) | `results/viral_diversity/beta_sorensen.tsv`, `beta_turnover.tsv`, `beta_nestedness.tsv`, `beta_multisite.tsv` | `viral_diversity` (optional) | [modules](../modules/README.md) |
| Per-vOTU prevalence, mean relative abundance and core vOTUs | `results/viral_diversity/prevalence.tsv`, `core_votus.tsv`, `core_summary.tsv` | `viral_diversity` (optional) | [modules](../modules/README.md) |

## Annotation

Gene-sharing summaries are in `results/gene_sharing/summary/`.
`query_assignments.tsv` and `prediction_evidence.tsv` contain the input IDs
reported by vConTACT3. If vConTACT3 read a sequence, found no predicted protein
and omitted its ID from the native export, `summary.json` lists it under
`omitted_query_ids`. The acceptance manifest binds the native tables that
document this case.


| I want | File | Produced by module | More |
|---|---|---|---|
| Per-tool annotation tables (taxonomy, function, lifestyle, host) | `results/viral_annotation/<tool>/native.tsv` (geNomAD also `taxonomy.tsv` and the chromosome/plasmid/virus scores `classification.tsv`) | `viral_annotation` (optional) | [modules](../modules/README.md) |
| Normalized evidence across tools | `results/viral_annotation/evidence.tsv`, `manifest.tsv` | `viral_annotation` (optional) | [modules](../modules/README.md) |
| Published feature table from the standalone PhaBOX module | `results/phabox/features.tsv`, `status.json` | `phabox` (optional) | [data dictionary](data-dictionary.md) |
| Features from declared products and their field descriptions | `results/result_summary/features.tsv`, `features.columns.tsv`, `feature_sources.tsv` | `result_summary` (optional) | [data dictionary](data-dictionary.md) |
| One annotation table per vOTU joined with abundance | `results/result_summary/annotation.tsv`, `abundance.tsv`, `sources.tsv` | `result_summary` (optional) | [results](results.md) |
| Which vOTUs look like bacterial chromosome or plasmid fragments, and why (a flag, not a filter) | `results/contamination_flags/votu_flags.tsv`; columns also appended to `results/result_summary/annotation.tsv` | `contamination_flags` (optional) | [modules](../modules/README.md) |
| AMG candidate genes with tiers and genome context (contig-end distance, nearby transposase/integrase, carrier flags); carriers kept or excluded | `results/amg_evidence/genes.tsv`, `votu_summary.tsv`, `carrier_selection.tsv`, `status.json` | `amg_evidence` (optional) | [modules](../modules/README.md) |

### Standalone summary reports

When configured separately, the summary modules write into their own folders under `results/`.

| Saved report | Module folder | Historical file location |
|---|---|---|
| Lifestyle by sample and group | `lifestyle_summary/` | `result_summary/lifestyle_by_sample.tsv`, `result_summary/lifestyle_summary.tsv` |
| Reported host associations and aggregates | `host_summary/` | `result_summary/host_coupling.tsv`, `result_summary/host_coupling_aggregates.tsv` |
| Taxonomy composition | `taxonomy_composition/` | `result_summary/extensions/taxonomy_composition_by_sample.tsv` |
| Reference novelty by representative and sample | `reference_novelty/` | `result_summary/extensions/novelty_by_votu.tsv`, `result_summary/extensions/novelty_by_sample.tsv` |
| Saved AMG evidence tables | `amg_summary/` | `result_summary/extensions/` |

The historical paths remain available through 0.1.0; removal is planned for 0.2.0. The lifestyle
and host files under `result_summary/` are byte copies of the `lifestyle_summary/` and
`host_summary/` products of the same run. When `result_summary` has sources for one of them, its
module must be enabled; otherwise `check` stops with
[CFG025](errors.md#cfg025-an-old-result_summary-report-is-now-a-copy-of-a-modules-products-and-that-module-is-off).
Without sources for a report, its historical files hold only the header and `status.json` records it
as `disabled`. Until the owner decides how imported tables reach those modules, a report with an
imported input (`result_summary.imports`, for example the matrices of `init --abundance-dir`) is
still calculated from `annotation.tsv` and `abundance.tsv`, with the earlier values.

## Report and run state

| I want | File | Produced by module | More |
|---|---|---|---|
| An HTML overview of the finished run | `report/index.html` (directly under the run directory) | `report` | [results](results.md) |
| Whether a module finished, and why not | `results/<module>/status.json`, `logs/<module>/` | every module | [recovery](recovery.md) |
| Which code, config and databases made the run | `provenance/` in the run directory | pipeline helper | [recovery](recovery.md) |
