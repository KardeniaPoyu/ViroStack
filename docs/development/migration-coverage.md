# Migration coverage and remaining assets

Internal migration inventory: which source outputs have an implementation path here. The migration reuses source helpers with the necessary wiring and targeted corrections. The private coverage inventory maps 37 general output categories; tool execution per module is recorded in [evidence](evidence.md).

## General capabilities in the candidate

| Capability | Implementation in this checkout |
|---|---|
| Project configuration, run and database control | `workflow/scripts/control/`, `workflow/scripts/databases/`, `workflow/DatabaseSnakefile` |
| Read QC, host filtering and assembly | `modules/qc/rules.smk`, `modules/host_filter/rules.smk`, `modules/assembly/rules.smk`, `workflow/scripts/reads/` |
| Viral callers, CheckV and catalog | `modules/viral_detection/rules.smk`, `modules/viral_quality/rules.smk`, `modules/viral_catalog/rules.smk`, `workflow/scripts/catalogs/` |
| Viral abundance and annotation | `modules/viral_abundance/rules.smk`, `workflow/scripts/abundance/`, `modules/viral_annotation/rules.smk`, `workflow/rules/annotation.smk` (shared DRAM-v flag correction), `workflow/scripts/annotation/` |
| MAG binning, QC/catalog, multi-focus collection, long-form abundance and annotation | `workflow/rules/mag.smk`, `modules/mag_collection/rules.smk`, `workflow/scripts/mag/` |
| Virus–MAG integration | `modules/mag_virus_integration/rules.smk`, `workflow/scripts/integration/` |
| Host prediction and gene sharing | `modules/host_prediction/rules.smk`, `workflow/scripts/host/`, `modules/gene_sharing/rules.smk`, `workflow/scripts/clusters/` |
| Functional panels, cross-sample microbial profiles, CRISPR, defense and microdiversity | `modules/functional_annotation/`, `modules/microbial_profiles/`, `modules/crispr/`, `modules/defense/`, `modules/microdiversity/`; shared CLI at `workflow/scripts/extensions/operations.py` |
| Reference annotation and taxonomy metadata join | `modules/reference_annotation/rules.smk`, `workflow/scripts/extensions/reference_tools.py` |
| Catalog quality, source summaries, viral composition and AMG/MGE/KEGG evidence | `modules/result_summary/rules.smk`, `workflow/scripts/summary/`, `workflow/scripts/tables/`, `modules/catalog_quality/rules.smk`, `modules/amg_evidence/rules.smk`, `modules/functional_summary/rules.smk`, `workflow/scripts/evidence/` |
| Explicit public-reference comparison and marker-family trees | `modules/reference_comparison/rules.smk`, `modules/marker_tree/rules.smk`, `workflow/scripts/comparison/` |
| Likely-bacterial / plasmid-like vOTU flags and AMG genome context | `modules/contamination_flags/rules.smk`, `workflow/scripts/contamination/`, `workflow/scripts/evidence/amg_context.py` |
| Eukaryotic rRNA extraction, optional chunked SILVA similarity and per-sequence LCA | `modules/euk_rrna/rules.smk`, `workflow/scripts/euk_rrna/`, `modules/euk_rrna/config.yaml` |
| Report navigation | `modules/report/rules.smk`, `workflow/scripts/control/report.py` |

## Executable assets still external

- **CheckV ANI helpers:** `workflow/scripts/vendor/checkv/anicalc.py` and `aniclust.py` are bundled; `aniclust.py` clusters every catalog, while `anicalc.py` runs only with `viral_catalog.ani_method: checkv_anicalc` (since 2026-11-19 the default pair ANI is ViroStack's `catalogs/pair_ani.py`, audit V03). They are modified copies of CheckV scripts (see the [licence inventory](licensing.md#the-checkv-helpers-are-not-unchanged-copies); found on 2026-11-16, earlier text said "unchanged"). An explicit configuration path can override either script and is snapshotted separately. Their CheckV notice is in `THIRD_PARTY_NOTICES.md`.
- **DeepVirFinder PyTorch protocol:** the protocol script `dvf.py` is not bundled (USC-RL v1.0, non-commercial); the run takes it from the user's clone of the pinned commit, next to `models/` or at `viral_detection.deepvirfinder_upstream`, checks its SHA-256 and applies the workflow's two marked changes (`workflow/scripts/vendor/deepvirfinder/`). A user-supplied script (`deepvirfinder_script`) runs as given. A separate model directory must contain the four expected `.pth` checkpoints. The pipeline requires matching `Y_pred` and `Y_true` calibration files in the same directory so they are validated and included in resource identity; the original script would report a p-value of 1.0 when a pair is absent. Models and calibration data are not bundled.
- **FAPROTAX:** the unmodified `collapse_table.py` and its README are bundled; an explicit script override is available. The matching `FAPROTAX.txt` database is separately configured and is not bundled. The adapter accepts TSV taxonomy tables; BIOM is not supported. The script version does not identify the database version.
- **Models and databases:** selected callers, annotation tools and host/functional methods require their own configured database, model or reference assets, including VIBRANT models and HMMs. User-supplied inputs and references keep their own identities.

Repository-owned helper scripts used by the migrated rules are in the directories above; the executables and databases they call come from the environments and registered resources.

## Deliberate exclusions and pending decisions

- Study-specific treatment, group statistics, research figures, manuscript narratives, samples and prior results are outside the general workflow migration; input metadata are not inferred from identifiers.
- PHROGs metadata normalization is implemented; the source PHROGs search was a stub and remains unsupported. Bracken has no migrated analysis rule.
- Gene sharing uses the selected vConTACT3 protocol; its outputs are not equivalent to the older vConTACT2-specific cluster and graph outputs. Plot-specific exports and research-specific analysis remain outside this general workflow.
- Third-party scripts are kept with their provenance; licenses, attribution and redistribution are decided at the release gates.
