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

Missing identifiers and unexecuted annotations never become numerical zero: a genuine zero in a sparse measurement means something different from a failed join or an absent annotation.

Classification, host prediction, lifestyle and gene-function fields retain evidence sources. Predicted hosts are not proof of infection, AMG context is not expression, and read abundance is not particle count or activity. Multi-tool disagreement is preserved or resolved by an explicitly documented method, not hidden voting.

Results depend on the selected tools, filters and reference catalog. Comparing different configurations requires acknowledging changes to candidate sets, representative selection and denominators. Existing sequence IDs are kept.

The offline preview is a lightweight file index with bounded TSV excerpts. It reads the latest attempt journal, available module `status.json` files and the completed-product receipt when present. It shows recorded states as written; an absent status is `unknown`. Receipt-listed files missing on disk and present files without a receipt entry are shown separately. It does not recheck product hashes.

The normal `report` rule still waits for every selected scientific target and writes `run/report/index.html`. For a failed or partly completed run, generate a **separate, read-only-source** preview with the existing renderer and a new absolute output directory outside the run and code tree:

```bash
python workflow/scripts/control/report.py --run /data/study-a/runs/failed-001 \
  --output-dir /data/study-a/support/report-preview-001
```

The output directory must not already exist. The command only reads the source run and writes `index.html` in the new directory; the run itself is untouched. Links point to files that existed when the preview was rendered, so a later change needs a new preview directory.

Viral abundance stores per-sample sorted BAMs and indexes with idxstats, coverage and flagstat under `results/viral_abundance/mapping/`, plus the breadth-filtered matrices (default policy), optional CoverM policy folders `coverm_primary/`, `coverm_strict/` and, when both are listed, `mapping_policy_sensitivity.tsv`. Gene-sharing summaries are under `results/gene_sharing/summary/`; the native vConTACT3 output remains under `work/gene_sharing/native/` with acceptance evidence. Keep both native and derived outputs when interpreting or transferring a run.

## Acceptance check of a finished run

```bash
python scripts/acceptance.py --run RUN [--output REPORT.md] [--json REPORT.json]
```

Read-only: it reads the latest attempt's effective configuration, the module states, the products receipt and the result tables, and never writes inside `RUN` (an output path inside the run is refused). Each check is `PASS`, `FAIL` or `SKIP` with a reason; the exit code is 0 when nothing failed and 1 otherwise. The checks: the latest attempt and every enabled module finished (`completed` or a valid empty state); `result_summary/annotation.tsv` has exactly one row per catalog vOTU; for vOTUs with several iPHoP candidates `iphop_confidence_score` is the highest candidate score; `imgvr_qcov` and `imgvr_scov` are within 0 to 1; `candidate_host_consensus` is never a no-prediction value; abundance vOTUs are in the catalog and the samples are the run's samples; external inputs and reused files still have the content the run recorded.

A pass means these invariants hold, not that the results are scientifically accepted. The report ends with an "Evidence draft" per enabled module (tool versions, input size, database identities, runtime per rule from `logs/MODULE/**/*.benchmark.tsv`, result counts, and an empty "remaining limits" line). It is a draft to hand to a maintainer; only a person updates `docs/development/evidence.md`.
