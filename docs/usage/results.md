---
description: "Each run separates formal results, intermediate work, logs, provenance and a lightweight report; this page lists the result states."
---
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

The offline preview is a lightweight file index with bounded TSV excerpts. It reads the latest attempt journal, the producers' status records and the completed-product receipt when present. A record's state is its `state` field (the public vocabulary above; a few producers keep their own word beside it in `status`, and a record from an earlier run may have only that word, which the HTML report shows as written); a module without `results/MODULE/status.json` shows the states of its per-sample or per-step records (`status.json`, `*.status.json`, `*_status.json` under `results/MODULE/`) with their counts, for example `completed (2), no_hits (1)`. It shows recorded states as written; an absent status is `unknown`. Receipt-listed files missing on disk and present files without a receipt entry are shown separately. It does not recheck product hashes.

The normal `report` rule still waits for every selected scientific target and writes `run/report/index.html`. For a failed or partly completed run, generate a **separate, read-only-source** preview with the existing renderer and a new absolute output directory outside the run and code tree:

```bash
python workflow/scripts/control/report.py --run /data/study-a/runs/failed-001 \
  --output-dir /data/study-a/support/report-preview-001
```

The output directory must not already exist. The command only reads the source run and writes `index.html` in the new directory; the run itself is untouched. Links point to files that existed when the preview was rendered, so a later change needs a new preview directory.

Viral abundance stores per-sample sorted BAMs and indexes with idxstats and coverage of the primary alignments and flagstat of every record under `results/viral_abundance/mapping/`, each policy's matrices in its own folder (the default policy CoverM `primary` in `coverm_primary/`, `breadth_filtered` in `breadth_filtered/`, `coverm_strict/` when listed), a copy of the default policy's tables at the unprefixed names in `results/viral_abundance/` with a `status.json` naming the policy, and, when both CoverM policies are listed, `mapping_policy_sensitivity.tsv`. Gene-sharing summaries are under `results/gene_sharing/summary/`; the native vConTACT3 output remains under `work/gene_sharing/native/` with acceptance evidence. Keep both native and derived outputs when interpreting or transferring a run.

## Acceptance check of a finished run

```bash
python scripts/acceptance.py --run RUN [--output REPORT.md] [--json REPORT.json]
```

Read-only: it reads the latest attempt's effective configuration, the module states, the products receipt and the result tables, and never writes inside `RUN` (an output path inside the run is refused). Each check is `PASS`, `FAIL` or `SKIP` with a reason; the exit code is 0 when nothing failed and 1 otherwise. The checks: the latest attempt and every enabled module finished (`completed` or a valid empty state); `result_summary/annotation.tsv` has exactly one row per catalog vOTU; for vOTUs with several iPHoP candidates `iphop_confidence_score` is the highest candidate score; `imgvr_qcov` and `imgvr_scov` are within 0 to 1; `candidate_host_consensus` is never a no-prediction value; abundance vOTUs are in the catalog and the samples are the run's samples (`result_summary/abundance.tsv` and the TPM matrix of the run's own default abundance policy, as its effective configuration records it, in that policy's folder: `viral_abundance/coverm_primary/` for the default CoverM `primary`, `viral_abundance/breadth_filtered/` for a run configured with `breadth_filtered` (the unprefixed names in a run of a release before the per-policy folders, decision B4-D5); a configuration that names no default policy is read as `breadth_filtered`; `SKIP` when there is no recorded configuration, viral_abundance is off, or the configuration records the pre-policy protocol `bwa_coverm_primary_strict`); external inputs and reused files still have the content the run recorded.

Four optional-module checks run only when their module is enabled (otherwise `SKIP`): `catalog_quality/quality_summary.tsv` has one row per catalog vOTU and `completeness` within 0 to 100 where present; `viral_diversity/alpha.tsv` has one row per sample and `bray_curtis.tsv` is square, symmetric, with a zero diagonal and values within 0 to 1; in the TPM matrix of the run's default policy, each sample column sums to 10^6 or to 0 (tolerance 1) under `breadth_filtered`, which renormalises over the retained pairs, and to at most 10^6 with no negative value under a CoverM policy, whose TPM is 0 below the breadth rule without renormalising (see the data dictionary); in both, a vOTU with a zero count in that policy's `votu_counts_breadth_filtered.tsv` has zero TPM and RPKM; every `scaffold` in `amg_evidence/genes.tsv` is a catalog vOTU and every `evidence_tier` is `high_confidence`, `review` or `not_supported`. There are no checks yet for `gene_sharing`, `mag_quality` or `mag_catalog`.

```bash
python scripts/acceptance.py --run RUN --evidence-row MODULE
```

prints one Markdown table row in the layout of the "By module" table of `docs/development/evidence.md` (Module, Level, Record, Next gate, Execution content), filled from the run's records with the level left as `L? (to decide)`. It is a draft to paste and edit by hand; the script never edits `evidence.md`.

```bash
python scripts/acceptance.py --run RUN --stage NAME [--note TEXT] [--dry-run] [--json FILE.json]
```

accepts a stage of a staged run (`config/stages.yaml`). Every enabled module of `NAME` and of the stages before it must have finished: each `status.json` holds `completed` or a valid empty state (a module without one is listed as `no status.json`, not assumed; the state is the record's `state`; a record from an earlier run that has only `status` is read as `status` reads it, through the word table in [status-schema](status-schema.md#module-states); a module without `results/MODULE/status.json` is read from its per-sample or per-step records at any depth, as `status` does, for example microbial_profiles' `metaphlan/S1.status.json` and `humann/S1/status.json`), and each declared output of the module (the targets the attempt recorded in `provenance/attempts/ID/stage-targets.json`) exists and, under `results/`, is a completed product in `provenance/products.json` with the same size. Then it writes `RUN/stages/NAME.accepted.json` with who accepted it and when, the run identity, the release, the SHA-256 of the effective configuration, every module's state and every checked file with its size. This is the only file the script writes inside a run; no rule reads it, so it reruns nothing, and it is never overwritten. `--dry-run` checks and prints without writing. Refusals have codes: `STG001` (the run is running or was interrupted), `STG002` (not complete; exit 1, problems listed), `STG003` (already accepted), `STG004` (the run's release did not record stage targets). `status` lists accepted stages (`accepted_stages` in `--json`). Like the checks above, acceptance means the workflow delivered the stage, not that the results are scientifically accepted.

A pass means these invariants hold, not that the results are scientifically accepted. The report ends with an "Evidence draft" per enabled module (tool versions, input size, database identities, runtime per rule from `logs/MODULE/**/*.benchmark.tsv`, result counts, and an empty "remaining limits" line). It is a draft to hand to a maintainer; only a person updates `docs/development/evidence.md`.
