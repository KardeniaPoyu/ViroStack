---
description: "Each run separates formal results, intermediate work, logs, provenance and a lightweight report; this page lists the result states."
---
# Results and evidence

Each run separates formal `results/`, intermediate `work/`, `logs/`, `provenance/` and the lightweight `report/`. Module result descriptions are under [modules](../modules/README.md). Keep sequence provenance, candidate/member/representative maps and meaningful filter audits with the relevant products.

When a run contains `results/result_summary/features.tsv`, use its qualified column names and the accompanying `features.columns.tsv` to read the values, types and units. Existing scripts can keep reading `annotation.tsv` for the established column names. The [data dictionary](data-dictionary.md) describes both conventions.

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

When the latest attempt succeeded and an enabled module has no standard status record, full-run
acceptance can use the module's own completion evidence. It checks the functional annotation
delivery and each configured panel, the iPHoP prediction receipt and delivered tables for each
configured mode, and the vConTACT3 receipt and summary files. It matches results against their
recorded size and SHA-256. For the HTML report, it checks that `report/index.html` exists inside
the run and is non-empty, and labels the check as file-only evidence. A missing or invalid receipt
or required product fails the module check. Existing standard status records take precedence.

Four optional-module checks run only when their module is enabled (otherwise `SKIP`): `catalog_quality/quality_summary.tsv` has one row per catalog vOTU and `completeness` within 0 to 100 where present; `viral_diversity/alpha.tsv` has one row per sample and `bray_curtis.tsv` is square, symmetric, with a zero diagonal and values within 0 to 1; in the TPM matrix of the run's default policy, each sample column sums to 10^6 or to 0 (tolerance 1) under `breadth_filtered`, which renormalises over the retained pairs, and to at most 10^6 with no negative value under a CoverM policy, whose TPM is 0 below the breadth rule without renormalising (see the data dictionary); in both, a vOTU with a zero count in that policy's `votu_counts_breadth_filtered.tsv` has zero TPM and RPKM; every `scaffold` in `amg_evidence/genes.tsv` is a catalog vOTU and every `evidence_tier` is `high_confidence`, `review` or `not_supported`. There are no additional table checks for `mag_quality` or `mag_catalog`.

```bash
python scripts/acceptance.py --run RUN --evidence-row MODULE
```

prints one Markdown table row in the layout of the "By module" table of `docs/development/evidence.md` (Module, Level, Record, Next gate, Execution content), filled from the run's records with the level left as `L? (to decide)`. It is a draft to paste and edit by hand; the script never edits `evidence.md`.

```bash
python scripts/acceptance.py --run RUN --stage NAME [--note TEXT] [--dry-run] [--json FILE.json]
```

accepts a stage of a run with stages declared by its modules. Every enabled module of `NAME` and of the stages before it must have finished: each `status.json` holds `completed` or a valid empty state (a module without one is listed as `no status.json`, not assumed; the state is the record's `state`; a record from an earlier run that has only `status` is read as `status` reads it, through the word table in [status-schema](status-schema.md#module-states); a module without `results/MODULE/status.json` is read from its per-sample or per-step records at any depth, as `status` does, for example microbial_profiles' `metaphlan/S1.status.json` and `humann/S1/status.json`), and each declared output of the module (the targets the attempt recorded in `provenance/attempts/ID/stage-targets.json`) exists and, under `results/`, matches the size and SHA-256 in `provenance/products.json`. Linked product paths are refused. Receipted status files are checked even when they are not stage targets. Then it writes `RUN/stages/NAME.accepted.json` with who accepted it and when, the run identity, the release, the SHA-256 of the effective configuration, every module's state and every checked file with its size. This is the only file the script writes inside a run; no rule reads it, so it reruns nothing, and it is never overwritten. `--dry-run` checks and prints without writing. Refusals have codes: `STG001` (the run is running or was interrupted), `STG002` (not complete; exit 1, problems listed), `STG003` (already accepted), `STG004` (the run's release did not record stage targets). `status` lists accepted stages (`accepted_stages` in `--json`). Like the checks above, acceptance means the workflow delivered the stage, not that the results are scientifically accepted.

A pass means these invariants hold, not that the results are scientifically accepted. The report ends with an "Evidence draft" per enabled module (tool versions, input size, database identities, runtime per rule from `logs/MODULE/**/*.benchmark.tsv`, result counts, and an empty "remaining limits" line). It is a draft to hand to a maintainer; only a person updates `docs/development/evidence.md`.

## Contract check of a finished run

```bash
python scripts/verify_contracts.py --run RUN [--json] [--tpm-tolerance TPM]
```

Checks a finished run against the four result contracts of decision B5-D4 (goal audit-batch5): checked by this script and its tests, not by a step inside the rules. Read-only like `acceptance.py`: it reads the latest attempt's effective configuration and the run's result files, writes nothing, and prints its report to stdout (text, or the JSON report `virostack.contracts/1` with `--json`). It checks whatever modules the run has: a check whose files the run does not have, because its module is not in the run, is `not applicable`; a module in the run whose files are missing fails. Each failure names its file and the reason. Exit code 0 when no check failed, 1 when one failed, 2 when `RUN` is not a run directory (`IDN001`).

| Contract | Check | Reads | Passes when |
|---|---|---|---|
| 1. Sequence and region identity | `representatives_unique` | `viral_catalog/representatives.fna`, else `inputs.viral_catalog` (found as `compare` finds it, with the content the run recorded) | each ID once, and no two representatives with one sequence (`compare` matches vOTUs by sequence, audit V55) |
| | `votu_ids_known` | every abundance matrix (`viral_abundance/**/votu_*.tsv`, and an imported set result_summary joined); the `votu` and `scaffold` columns of result_summary's tables; `scaffold` of `amg_evidence` tables and of an imported `result_summary.extensions.amg_genes`; `votu` of `contamination_flags/votu_flags.tsv`; `contig_id` of `catalog_quality`'s tables; `parent_id` of `viral_annotation` evidence rows other than proteins; the representatives of `clusters.tsv` and `membership.tsv` | every vOTU ID is a representative |
| | `membership_rules` | `viral_catalog/clusters.tsv`, `members.tsv`, `membership.tsv`, or the `clusters` and `members` of `result_summary.imports` | the rules of `workflow/scripts/catalogs/membership.py` hold (`CFG021`, audit V54); every representative heads a cluster; `membership.tsv` holds exactly the pairs of `clusters.tsv` |
| | `region_coordinates` | `viral_quality/SAMPLE/decisions.tsv` with the same folder's `quality_summary.tsv`; `catalog_quality/contamination.tsv` | 1 <= `region_start` <= `region_end` <= the parent's CheckV `contig_length`, with `coordinates` and `length` agreeing; every `region_coords_bp` span within `contig_length`, which is the representative's length |
| 2. Sample-to-carrier relation | `matrix_sample_columns` | the matrices above, `sample_mapping_summary.tsv`, and the `sample_id` of result_summary's tables | a matrix of the run has one column per sample of the samples table the attempt recorded, and no other (an imported matrix may cover some samples, as result_summary accepts; such matrices are named in the detail); every `sample_id` is a sample of the run |
| | `member_samples` | `members.tsv` (the run's or the imported one) | each `sample_id` is a sample of the run, or empty: an unattributed global candidate (audit V50), counted in the detail |
| | `amg_positive_samples` | `amg_evidence` tables with `positive_samples` and an imported `result_summary.extensions.amg_genes` | every name is a sample of the run; `not applicable` for a gene table from before 2026-11-20 (audit V44) |
| 3. Abundance set and its source | `summary_abundance_set` | `result_summary/status.json`, `sources.tsv` | `abundance`, `abundance_origin` and `abundance_policy` are recorded (a summary from before 2026-11-20 fails, audit V48); the rows `counts`, `tpm`, `rpkm` and `mean_depth` share one state and one origin, the status's; `this_run`: four files of one policy folder of this run under their own names, whose `status.json` names `abundance_policy`, the run's recorded `viral_abundance.default_policy`; `imported`: policy `explicit`, four paths outside the run, those of `result_summary.imports` |
| | `summary_matrices_one_shape` | the four files `sources.tsv` names | identical vOTUs and identical sample columns |
| | `default_policy_copies` | `viral_abundance/status.json` (decision B4-D5) | the unprefixed files are byte copies of the default policy's folder, all six of them, and the policy is the one the configuration names; `not applicable` for a release before B4-D5 |
| | `tpm_column_sums` | every `votu_tpm.tsv` under `viral_abundance/`, and an imported TPM matrix result_summary joined | under `breadth_filtered` each sample sums to 10^6 or 0; under a CoverM policy or an imported set to at most 10^6, since CoverM's TPM is set to 0 below the breadth rule without renormalising ([data dictionary](data-dictionary.md#abundance-resultsviral_abundance), risk R14); a sum of 0 only where that set's `votu_counts_breadth_filtered.tsv` counts no read; no negative or non-numeric cell. Tolerance `--tpm-tolerance`, default 1 TPM: six decimals move a sum by at most 0.5 TPM per million vOTUs |
| 4. Execution status | `status_records` | every `status.json`, `*.status.json` and `*_status.json` under `results/` | the state reads through `lib/states.py` as `status` reads it: a public word, or an older word it translates (`succeeded`, `no_candidates`, ..., still written by several producers), which the detail counts; an unknown word or an unreadable record fails |
| | `summary_state_words` | the `state` and `*_state` columns of result_summary's tables (not `abundance.tsv`, whose columns past its own are the samples table's, not other columns of the samples table, not `checkv_contamination_state`); `state`, `abundance`, `lifestyle` and `host` of its `status.json`; `state` and `source_states` of `extensions/*_status.json` | public words only (decision B5-D4): an older word such as `provided` fails, with the word it stands for |

A path in `sources.tsv` is the one the summary job saw; a path under the run's recorded `run.directory` is read from `RUN`, so a moved or copied run is checked against its own files. The samples come from the samples table the latest attempt recorded (`PROJECT/.workflow/configurations/ID/samples.tsv`): a run copied without its project fails the sample checks with that reason. Like `acceptance.py`, a pass means these contracts hold for the files named, not that the results are scientifically accepted.
