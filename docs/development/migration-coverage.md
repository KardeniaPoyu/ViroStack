# Migration coverage and remaining assets

This is an internal migration inventory, not a claim of scientific equivalence or permission to publish. Rules and helpers listed as present still require the validation described in [implementation status](implementation-status.md). Project data, installed environments and reference databases are deliberately separate from the checkout.

## General capabilities in the candidate

| Capability | Implementation in this checkout |
|---|---|
| Project configuration, run and database control | `workflow/scripts/control/`, `workflow/scripts/databases/`, `workflow/DatabaseSnakefile` |
| Read QC, host filtering and assembly | `workflow/rules/reads.smk`, `workflow/scripts/reads/` |
| Viral callers, CheckV and catalog | `workflow/rules/viruses.smk`, `workflow/rules/catalog.smk`, `workflow/scripts/catalogs/` |
| Viral abundance and annotation | `workflow/rules/abundance.smk`, `workflow/scripts/abundance/`, `workflow/rules/annotation.smk`, `workflow/scripts/annotation/` |
| MAG binning, quality, catalog, abundance and annotation | `workflow/rules/mag.smk`, `workflow/scripts/mag/` |
| Host prediction and gene sharing | `workflow/rules/host.smk`, `workflow/scripts/host/`, `workflow/rules/gene_sharing.smk`, `workflow/scripts/clusters/` |
| Functional panels, microbial profiles, CRISPR, defense and microdiversity | `workflow/rules/extensions.smk`, `workflow/scripts/extensions/` |
| Reference annotation and taxonomy metadata join | `workflow/rules/reference_extensions.smk`, `workflow/scripts/extensions/reference_tools.py` |
| Catalog quality, source summaries and AMG/MGE/KEGG evidence | `workflow/rules/summary.smk`, `workflow/scripts/summary/`, `workflow/scripts/tables/`, `workflow/rules/evidence.smk`, `workflow/scripts/evidence/` |
| Report navigation | `workflow/rules/report.smk`, `workflow/scripts/control/report.py` |

## Executable assets still external

- **CheckV ANI helpers:** `workflow/scripts/vendor/checkv/anicalc.py` and `aniclust.py` are bundled unchanged as defaults. An explicit configuration path can override either script and is snapshotted separately. Their upstream attribution is retained in the scripts; release compatibility and redistribution review remain pending.
- **DeepVirFinder PyTorch protocol:** the protocol script is bundled as an internal candidate; an explicit external override remains available. A separate model directory must contain the four expected `.pth` checkpoints. The pipeline requires matching `Y_pred` and `Y_true` calibration files in the same directory so they are validated and included in resource identity; the original script would report a p-value of 1.0 when a pair is absent. Models and calibration data are not bundled. Script provenance and licensing remain under review.
- **FAPROTAX:** the internal candidate bundles the unmodified `collapse_table.py` and its accompanying README; an explicit script override remains available. The matching `FAPROTAX.txt` database is separately configured and is not bundled. The adapter accepts TSV taxonomy tables; BIOM is not supported. The bundled script version does not establish the database version.
- **Models and databases:** selected callers, annotation tools and host/functional methods require their own configured database, model or reference assets, including VIBRANT models and HMMs. The registry and configuration describe bindings, not provisioned data. User-supplied existing inputs and references retain their own identities.

Repository-owned helper scripts used by the migrated rules are included in the directories above. Their presence does not imply that the external executables, ancillary files, or databases invoked by those helpers are installed.

## Deliberate exclusions and pending decisions

- Study-specific treatment, group statistics, research figures, manuscript narratives, samples and prior results are outside the general workflow migration; input metadata are not inferred from identifiers.
- The source PHROGs search was a stub, so no search is implemented here. Bracken has no migrated analysis rule. Neither should be represented as a completed capability.
- Package and executable versions, external model/code compatibility, source equivalence, licenses and attribution remain for the later review. Preserve locally available third-party scripts and their provenance for the internal candidate; unresolved publication permissions do not prevent making an internal preservation copy. Do not publish or redistribute without the separate clearance decision.
