# Changelog

## 0.1.0-dev — development candidate

- Establish a generic configuration-driven workflow with external project/run directories.
- Separate analysis code, shared resources, logs, provenance and private support cases.
- Add explicit reference preparation and read-only registration, generic local/Slurm profiles, and version-bound AI use/maintenance instructions.
- Require an explicit defaults contract for schema 1; unbound historical configurations are not interpreted automatically. Materialization writes a separate configuration, run and diff.
- Support optional MAG candidate assembly sequence-membership checks; absent assembly evidence remains unverified and does not prove historical sample origin.
- Require schema 2 full-directory resource receipts; register to a new receipt path, preserving existing databases and receipts.
- Pin CheckV and its called scientific dependencies to the identified source versions.
- Add `pipeline.py extend --from-run`: a new run that adds modules and explicitly reuses completed, hash-verified products of a finished run (`config/reuse.yaml` binds products to inputs; the reuse record is part of the new run's provenance and shown by `status`).
- Add a focused abundance rule-to-summary interface regression and clarify applicability checks for public defect reports.
- Separate each database preparation invocation into a fresh operation root; canonical resource paths remain stable.
- Correct DRAM-v 1.4.6 auxiliary flags before any downstream use: `A` (cell-entry CAZy; the `.hmm` suffix prevented matching) and `T` (transposon PFAM without descriptions) are re-derived from DRAM's own constants. Every consumer reads `annotations.tsv` via one resolver; DRAM's value stays in `amg_flags_native`. **Output change:** high-confidence AMG sets can shrink.
- Defaults contract 2: adds the `sample_summary`, `viral_diversity` and `crispr_host_prediction` module templates. Contract 1 configurations need the matching earlier release or migration.
- Restore three general computations from the source workflows as modules: `sample_summary` (QC, assembly, candidate-support, CheckV and catalog tables), `viral_diversity` (alpha, relative-abundance Bray-Curtis, PCoA) and `crispr_host_prediction` (CrisprOpenDB). Relative to the source scripts: undefined values are `NA` instead of 0, candidate support and CheckV counts are long tables, the catalog median is the true median, missing upstream files are errors, and Bray-Curtis uses relative abundance.
- Add the public result state `not_applicable`. External source checkouts exclude `.git` from their identity.
- Bound MEGAHIT's SdBG memory to 80% of the rule's `mem_mb`; add a separate read-only report preview for failed or partial runs.
- Fix three environment specifications found on a real Linux install: `setuptools<81` for DRAM-v and CONCOCT (`pkg_resources`), Python 3.12 for HUMAnN 3.9 (only build available). Tool versions are unchanged; reinstall pending.
- Production claims remain gated on clean Linux environments, real reference/tool smoke tests, scientific regression and Slurm acceptance.

No historical study results or prior production acceptance are inherited by this version.
- `result_summary` lists CrisprOpenDB (`crispr_host_prediction`, same run only) as parallel host evidence: new `crispropendb_*` annotation columns, `crispropendb` host edges, and a `crispropendb` source state; it is never counted in `host_consensus.tsv`.
