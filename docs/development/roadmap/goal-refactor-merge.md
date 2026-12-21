# Goal: bring the plugin refactor to its merge bar (2026-12-21)

## The bar (revised by the owner 2026-12-21)

The owner wants no further refactor after the merge: anything in core that still knows a specific
tool or module goes before the merge; pure file moves can wait.

Before the merge:

1. (a) The summary build reads only the catalogue plus the declared typed products (`votu_features@1`
   and the other declared kinds) merged by `votu`. No hard-coded tool list, no tool-prefixed field
   list and no fixed adapter table is left in core; the retained route (`retained_build.py` and the
   native-table readers it dispatches) goes.
2. (b) `annotation.tsv` is generated only from the mapping file in the `result_summary` module
   directory (`legacy-columns.json`).
3. (c) Owner decisions 1 and 2 below, with their compatibility copies.
4. Each change comes with a test that fails on the old code. The full local `python scripts/check.py`
   (not `--quick`), `plan_fingerprint.py check`, `evidence_digest.py check` and the catalog-smoke
   example pass.
5. The baseline regression replay of the previous session (`scripts/compare_baseline.py`, the five
   groups recorded below) is re-run and every difference explained; outputs that change only because
   of decision 2 are expected.

Owner decisions (2026-12-21), answering the two questions at the end of this file:

1. Old report paths when `lifestyle_summary` / `host_summary` are not running: the old writer is not
   kept. The run stops with a new error code whose NEXT line tells the user to enable the new module.
   When the new modules run, the old paths are byte copies of the new products, kept for one release.
2. Host report values: the old path takes the new values (`iphop:default`, the new CrisprOpenDB
   `method` text). CHANGELOG records this as a method change (column value meaning), separate from
   refactoring.

Cluster acceptance is not part of this bar.

## Post-merge checklist (left open on purpose)

- Built-in modules move to the external-module layout (pure file moves; the loader accepts both):
  `workflow/rules/{abundance_projection,common,databases}.smk`, `modules/mag_catalog/mag.smk` with the
  shared MAG work directory, per-module directories under `workflow/scripts/`.
- The R reader in the paper scripts (`read_votu_features` by `product.column` with type checks from
  `features.columns.tsv`); needs a `features.tsv` from a run on this code.
- The `functional_summary` fallback to `result_summary` (accepted bridge, owner decision 2026-12-05).
- All cluster acceptance (list below).

## Items

Merge first:

- [x] Merge `origin/main` into the branch, keeping main's fixes (DRAM GenBank patch environment,
      vConTACT3 queries without proteins, methods tool versions), moved into the module layout
      where the refactor relocated files. Re-run `plan_fingerprint.py check` and evidence digests.

Code and compatibility items (from goal-decouple.md):

- [x] AMG summary placement: `amg_summary` or fold into `amg_evidence`; record why.
- [ ] `result_summary` names no module; `build.py` reads only the catalogue plus every
      `votu_features` product (built-in, external, imported) merged by `votu`. (First half done, see below.)
- [ ] `annotation.tsv` is a compatibility view defined by a mapping file in the module directory.
- [ ] Old output paths (e.g. `results/result_summary/lifestyle_by_sample.tsv`) kept one release as
      compatibility copies byte-identical to the new products.
- Post-merge (revised bar): built-in modules in the external-module layout; the `00_common.R` reader.
- [x] Regression hunt with `scripts/compare_baseline.py`; every difference explained (replayable groups; see below).
- Accepted open item: the `functional_summary` fallback to `result_summary` stays as a bridge
  (owner decision 2026-12-05). Not removed in this round.

Rules: a method change gets its own `CHANGELOG.md` entry, separate from refactoring; each fix comes
with a test that fails without it. An item that needs an owner decision (scientific meaning, column
meaning, threshold) stops and its question goes to the end of this file.

## What "done" means

- Every item above is checked, or has a written reason it is open (owner question, accepted bridge,
  or outside the local bar).
- `python scripts/check.py` (full) passes on the final commit; the toy/fixture acceptance passes.
- Plan fingerprints and evidence digests are current, with the reason for each change in the commit.
- No push, no merge into `main`; the owner merges.

## Post-merge cluster checklist

Owner or groupmates run these on the cluster after the merge:

1. 1-sample timing run of the section under test; extrapolate to the full sample and vOTU count
   and write the estimate down before starting anything longer.
2. Eight-group baseline replay in one go (`scripts/compare_baseline.py`, all groups).
3. Two-sample trial, BWA + CoverM primary, compared with the old catalogue.
4. Stop the controller once, then `resume` the same run.
5. Route-two recipe with the real tools on the cluster.
6. Compare the results with the gold standard; write the differences into the handoff.

## Record (2026-12-21)

**Merge.** `origin/main` 6429515 merged. vConTACT3 omissions went into
`modules/gene_sharing/scripts/vcontact3_products.py` (the `workflow/scripts/clusters` file stays the
compatibility wrapper; the tests now load the module file, because a monkeypatch on the wrapper does
not reach the functions it re-exports). The methods per-module tool versions keep `module_versions`;
the IMG/VR blast environment is declared as `tool_environments` in `modules/viral_annotation/module.yaml`,
so `control/methods.py` names no module. Post-deploy identity tests point at
`modules/gene_sharing/envs/vcontact3.post-deploy.sh`; the DRAM-v script stays beside `workflow/envs/dramv.yaml`.
Eight fingerprints gained post-deploy files and new content hashes, no command changed; the gene_sharing
evidence row was rebound with main's reasons plus R28.

**AMG summary placement: a separate `amg_summary` module.** Its input is the saved evidence table, so it
can run without `amg_evidence`; the three old reports (context, tiers, host) keep their bytes; folding it
into `amg_evidence` would make the evidence module carry abundance and host inputs it does not otherwise
need. Still open inside it: `legacy_reports.smk` reads `result_summary`'s `annotation.tsv` and
`abundance.tsv` (see the compatibility-copy item below).

**`result_summary` names no module (first half of the item).** The annotation view reads producer tables
from `legacy_summary_sources` declarations in each producer's `module.yaml` (viral_annotation through a
hook, host_prediction, crispr_host_prediction, contamination_flags, catalog_quality, viral_catalog):
table, status, the role an import replaces, the typed product that can stand in, the iPHoP native
companion. All 54 planned commands are unchanged (`plan_fingerprint.py check`: only module.yaml content
hashes differ). `tests/test_result_summary_reads_declared_sources.py` fails on the earlier view. Left:
`modules/result_summary/hooks.py` still asks for `viral_abundance` by name (abundance default), and the
retained route (`retained_build.py`, `legacy-columns.json` adapters) still exists next to the typed
route; `build.py` reading only typed products needs that route gone, which is the next item.

**Regression hunt.** `compare_baseline.py` at a376ac9 (merge plus module map) against the D0 baseline,
groups synthetic, methods, combined, recipe-plan-gold with the F4 adapters, solo with a private M1
driver revision (the F4 capture driver refused `sample_summary_tables` without the empty `--catalog=`
that main 17f9ad7 stopped rendering; M1 reads an absent empty input as that empty value). Result:
every compared product equal or a declared new product, except these, all explained:
- methods drafts (7 scenario exports, 3 synthetic drafts): the iPHoP batching sentence (main, merged
  2026-12-05), the removed `table_adapters` row (D5), new `kegg.tpm`/`kegg.counts` rows (functional_summary,
  `extend` connection, in CHANGELOG); export manifests change with the drafts' hashes.
- `combo/all_modules` `feature_status.json`: a declared new product whose digest moved with its inputs.
Not replayed: `archives` (its archived inputs are no longer at the recorded path in the research
workspace), `r` and `plan-comparison` (the plan side is covered by the 54 fingerprints). Records are in
the research workspace, `work/decouple-20261120/merge-f4-replay-a376ac9/` and `merge-m1-solo-a376ac9/`.

**Still open, and why.**
- `build.py` only reads typed products / `annotation.tsv` only from the mapping: the retained route still
  builds `annotation.tsv` for imports and older inputs. Removing it needs each retained input to have a
  typed equivalent with a byte comparison per table; the 2026-12-05 estimate (a day or more) holds.
- Old paths as byte copies of the new products: `results/result_summary/lifestyle_*.tsv` and
  `host_coupling*.tsv` are still written by the old writer from `annotation.tsv`. The typed
  `host_summary` reads `host_links@1` products and the old writer reads the annotation columns; whether
  the two give the same bytes has not been shown; on the replayed fixture they do not (owner questions 1, 2).
- Built-in modules in the external layout: `workflow/rules/{abundance_projection,common,databases}.smk`,
  `modules/mag_catalog/mag.smk` with the shared MAG work directory, and per-module directories under
  `workflow/scripts/` remain. Mechanical but wide; each move changes fingerprints and needs the replay.
- `00_common.R` reader: the reader exists in the research workspace (`read_votu_features` in
  `annotation_inputs.R`, sourced through `analysis_inputs.R`; type checks from `features.columns.tsv`).
  The paper scripts still read the archived `votu_annotation.tsv`, which has no field dictionary; moving
  them needs a `features.tsv` from a run on this code, i.e. the cluster run below.
- Accepted bridge: `functional_summary` falls back to `result_summary` (owner, 2026-12-05).

**Checks on f5d41ed.** `python scripts/check.py` (full): 2,634 passed, 11 skipped; 54 of 54 plan
scenarios identical; 10 of 10 bound evidence rows match; demo create/check/plan passed. Catalog-smoke
toy: `create_project.py` and `pipeline.py check` passed; `plan` with its profile needs Conda, which this
machine does not have, so it was not run here.

## Owner questions

(Added while working; one per line, each with what each option would change.)

1. **Old report paths when the new module is off.** When `lifestyle_summary`/`host_summary` run in the
   same run, the old `results/result_summary/` reports can become copies of their products. When they do
   not run: (A) keep the old writer for one release, so existing configurations give the same files, or
   (B) make the old path require the new module (CFG error with NEXT), so every old path is a true copy.
   A changes nothing for existing projects but keeps two writers for a release; B removes the second
   writer now but changes the DAG of every recipe with `result_summary` and asks users to enable the
   modules.
2. **What the host columns of the old report mean (column meaning).** In the replayed `combo/all_modules`
   fixture the old `host_coupling.tsv` says `source=iphop` and, for CrisprOpenDB,
   `method=CrisprOpenDB;native_level=genus;host_rank=genus`; the `host_links@1` products that
   `host_summary` reads say `source=iphop:default` and `method=fixture`. A byte copy of the new product at
   the old path therefore changes the old file's `source` and `method` values. Options: (A) the old path
   keeps the old values for its compatibility release (so it is not a copy of the new product), or
   (B) the old path takes the product's values and CHANGELOG records the changed columns. The
   lifestyle reports showed no such difference in the module's own fixture test, but have not been
   compared on a full fixture either.
