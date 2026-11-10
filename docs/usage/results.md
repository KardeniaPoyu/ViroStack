# Results and evidence

Each run separates formal `results/`, intermediate `work/`, `logs/`, `provenance/` and the lightweight `report/`. Module result descriptions are under [modules](../modules/README.md). Keep sequence provenance, candidate/member/representative maps and meaningful filter audits with the relevant products.

| State | Meaning |
|---|---|
| disabled | The module was not requested |
| unavailable | Required inputs or supported assets are absent |
| empty_candidates | Upstream analysis completed but produced no candidates |
| filtered_all | Candidates existed and every candidate was excluded by declared criteria |
| no_hits | A completed search found no accepted hits |
| not_applicable | The quantity is undefined for this object (for example, the diversity of a sample with zero total abundance); values are NA, not 0 |
| failed | Execution or content validation failed |
| completed | The requested computational products passed their declared checks |

Missing identifiers or unexecuted annotations must not silently become numerical zero. A genuine zero in a sparse measurement has different meaning from a failed join or absent annotation.

Classification, host prediction, lifestyle and gene-function fields retain evidence sources. Predicted hosts do not prove infection. AMG context does not establish expression. Read abundance is not absolute particle count or activity. Multi-tool disagreement is preserved or resolved by an explicitly documented method, not hidden voting.

Results depend on the selected tools, filters and reference catalog. Comparing different configurations requires acknowledging changes to candidate sets, representative selection and denominators. Existing sequence IDs are not renamed merely to make software naming generic.

The offline preview is a lightweight file index with bounded TSV excerpts. It reads the latest attempt journal, available module `status.json` files and the completed-product receipt when present. It shows recorded states as written; an absent status is `unknown`, not proof of `not_run` or success. Receipt-listed files missing on disk and present files without a receipt entry are shown separately. The preview does not recheck product hashes, validate biological results or compute publication statistics.

The normal `report` rule still waits for every selected scientific target and writes `run/report/index.html`. For a failed or partly completed run, generate a **separate, read-only-source** preview with the existing renderer and a new absolute output directory outside the run and code tree:

```bash
python workflow/scripts/control/report.py --run /data/study-a/runs/failed-001 \
  --output-dir /data/study-a/support/report-preview-001
```

The output directory must not already exist. This command only reads the source run and writes `index.html` in the new directory; it does not resume Snakemake, change run identity, create missing scientific products or mark a failed attempt complete. Result, log, provenance, bundled reference-registry and documentation links point to files that existed when the preview was rendered. The attempt and module tables are diagnostic records, not a guarantee that every selected module completed. A later log or result change requires a new preview directory.

Viral abundance stores per-sample sorted BAMs and indexes with idxstats, coverage and flagstat under `results/viral_abundance/mapping/`, plus the breadth-filtered matrices (default policy), optional CoverM policy folders `coverm_primary/`, `coverm_strict/` and, when both are listed, `mapping_policy_sensitivity.tsv`. Gene-sharing summaries are under `results/gene_sharing/summary/`; the native vConTACT3 output remains under `work/gene_sharing/native/` with acceptance evidence. Preserve both native and derived outputs when interpreting or transferring a run. These files indicate computational products, not scientific acceptance.
