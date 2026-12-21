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
3. Imported tables and matrices (question 3): option (C) for this merge. Imports keep the old
   calculation for one release, strictly in the import case. Option (A), imports as typed products of
   their owner modules and the four matrices as an imported `abundance_set@1`, is delivered by the
   takeover redo on the merged main, which then removes the old calculation.
4. Consensus taxonomy (question 4): `taxonomy_consensus` alone owns the IMG/VR thresholds; the
   duplicate `result_summary.extensions.imgvr_identity_percent`/`imgvr_query_coverage_percent` go (a
   default that differed would be a CHANGELOG method change). When the summary has taxonomy sources and
   `taxonomy_consensus` is off, the run stops with an error code whose NEXT line says to enable it;
   the consensus columns are never left silently empty.

Cluster acceptance is not part of this bar.

## Post-merge checklist (left open on purpose)

- Built-in modules move to the external-module layout (pure file moves; the loader accepts both):
  `workflow/rules/{abundance_projection,common,databases}.smk`, `modules/mag_catalog/mag.smk` with the
  shared MAG work directory, per-module directories under `workflow/scripts/`.
- The R reader in the paper scripts (`read_votu_features` by `product.column` with type checks from
  `features.columns.tsv`); needs a `features.tsv` from a run on this code.
- The `functional_summary` fallback to `result_summary` (accepted bridge, owner decision 2026-12-05).
- All cluster acceptance (list below).
- Imports as typed products (decision 3, option A), delivered by the takeover redo on the merged main:
  each `result_summary.imports` table becomes a typed product of its owner module, the four abundance
  matrices an imported `abundance_set@1`; then the old calculation kept for imports goes (the
  `recomputed` branch of `publish_summary_reports.py`, the import-only consensus derivation and the
  retained readers).

## Items

Merge first:

- [x] Merge `origin/main` into the branch, keeping main's fixes (DRAM GenBank patch environment,
      vConTACT3 queries without proteins, methods tool versions), moved into the module layout
      where the refactor relocated files. Re-run `plan_fingerprint.py check` and evidence digests.

Code and compatibility items (from goal-decouple.md):

- [x] AMG summary placement: `amg_summary` or fold into `amg_evidence`; record why.
- [x] `result_summary` names no module; `build.py` reads only the catalogue plus every
      `votu_features` product (built-in, external, imported) merged by `votu`. Done for every run whose
      summary imports no source (2026-12-22 record); a summary with an import keeps the old calculation
      for one release (decision 3), and option A is on the post-merge checklist.
- [x] `annotation.tsv` is a compatibility view defined by a mapping file in the module directory.
      Fixed and sparse columns come from `legacy-columns.json`; the old route still writes it for a
      summary with an import, for one release (decision 3).
- [x] Old output paths (e.g. `results/result_summary/lifestyle_by_sample.tsv`) kept one release as
      compatibility copies byte-identical to the new products. Done for every report whose sources
      are products of the run (decisions 1 and 2); a report with an imported input keeps the old
      calculation for one release (decision 3).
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

## Record (2026-12-21, second session: bar items b and c)

**Done (c), decisions 1 and 2.** New error code `CFG025`, declared by `result_summary` (core names no module). `lifestyle_summary` and `host_summary` declare
`compatibility_reports` (old file name to product); `result_summary`'s hook
`summary_report_copies` lists the copies, and `publish_summary_legacy_reports` copies the bytes
(SHA-256 checked) instead of recomputing. With the sources present and the owner module off, `check`
stops with CFG025. `host_summary` now also reads the PhaBOX and IMG/VR host columns from
`votu_features@1` (the old report had them), and both modules accept an input catalogue FASTA (the
catalog recipe has no `votu_catalog@1` product). Both ecology recipes and `combo/all_modules` enable
the two modules. CHANGELOG has the method change (host values) and the refactor entry apart.
Tests: `tests/test_summary_report_copies.py`, `modules/host_summary/tests` (feature host rows);
each fails on 13333b3. A report with an imported input keeps the old calculation (question 3).

**Done (b) for the typed route.** `legacy-columns.json` lists `sparse_columns`; the view admits no
other extra column (`tests/test_assemble_summary.py::test_a_column_outside_the_mapping_file_stays_out_of_the_annotation_view`
fails on 90e0c94). Native CheckV columns the list does not name enter under the declared `checkv_`
prefix, as in D0, so the D0 gold hashes of `tests/test_compatibility_view.py` and the catalog_quality
retained-header test still hold.

**Decisions 3 and 4 (answered the same day).** Thresholds: `taxonomy_consensus` hook
`taxonomy_thresholds` is the only reader; `result_summary.extensions.imgvr_*` are declared moved
(`moved_parameters` now accepts a dotted name), so `check` names their new place and methods drafts keep
the two rows. Defaults were equal (95, 85): no value changes. CFG026 (declared by `result_summary`):
the summary has geNomad, PhaBOX or IMG/VR from this run and `taxonomy_consensus` is off; the source
roles are declared by `taxonomy_consensus` (`legacy_summary_derivations.consensus.sources`). Both
ecology recipes enable it. `tests/test_taxonomy_ownership.py` (5 tests) fails on f956c01.

**Open (a).** With decision 3 the retained route may stay only for imports; today it still builds
`annotation.tsv` whenever a this-run producer has no typed stand-in (`legacy_summary_sources` without
`typed_product`: the viral_annotation tools, iPHoP, CrisprOpenDB, contamination flags), whenever
`feature_products` are listed, or with a non-legacy taxonomy policy. Left for (a): route those roles
through their typed products, give the IMG/VR metadata columns (`imgvr_lineage`, `imgvr_host`, ...) a
typed product, compare `annotation.tsv` byte for byte per role, then restrict `_needs_legacy` to
imports. Not started in this session; estimate unchanged (a day or more).

**Replay at d3dfd00** (same groups, adapters and controller as a376ac9; records in the research
workspace, `merge-f4-replay-d3dfd00/`, `merge-m1-solo-d3dfd00/`). Not a pass: every group stopped in
the private capture harness, each at the decision-1 interface, before most products were compared.
- methods: 33 equal; the 4 changed exports have the same digests as the explained a376ac9 differences;
  the run stopped at `combo/all_modules` with RUN003, because the harness writes a run without a frozen
  release and `host_summary` is a contributed module, whose methods need one.
- combined, solo (M1): the harness allow-list of `publish_summary_legacy_reports` options does not know
  `--copies`.
- recipe-plan-gold: the harness has no saved input for the new copy inputs (`host_summary/host_coupling.tsv`).
- synthetic: 63 of 65 cases pass; the two failures are D0 tests that expect old report rows from a
  standalone summary build, which decision 1 replaced by copies (empty headers without the modules).
Next step: a harness revision in the research workspace that allows the new options, supplies the two
modules' products and freezes a release; then re-run and compare product by product.

**Replay at 7b85d1b** (after decisions 3 and 4; `merge-f4-replay-7b85d1b/`, `merge-m1-solo-7b85d1b/`):
`differences.tsv` identical to d3dfd00 (same 33 equal, same 4 explained method-export changes); the
stops are the same, except that recipe-plan-gold now stops one rule earlier, at the new
`taxonomy_consensus` input of `build_result_summary` (decision 4). Same next step, plus the harness must
supply the `taxonomy_consensus` products.

**Catalog-smoke with Conda (2026-12-22, at 990654f).** With a local Miniforge Conda, the README steps
`create_project.py`, `pipeline.py check` and `pipeline.py plan --profile` passed (8 planned jobs,
`build_viral_catalog` through `publish_catalog_membership_features`). `prepare` and `run` were not run
on this machine: the pinned environments are linux-64 and this machine is macOS arm64 (needs Linux
x86_64).

## Record (2026-12-22: bar item a, harness revision, replay)

**Done (a).** Every summary source a module of this run writes is read through the `votu_features@1`
product its producer declares in `legacy_summary_sources` (`typed_product`, or `typed_products` for
viral_annotation's five tools): iPHoP `host_prediction.features`, CrisprOpenDB
`crispr_host_prediction.features`, `contamination_flags.flags`, the consensus from
`taxonomy_consensus.taxonomy`. The IMG/VR metadata (`imgvr_lineage`, `imgvr_host`,
`imgvr_host_method`) has a typed stand-in, `result_summary.imgvr_metadata`, projected from the imported
reference table for this run's designated IMG/VR targets (rule `project_summary_imgvr_metadata`).
Explicit `feature_products` pass through with their `feature_columns`; a non-legacy taxonomy policy is
recorded in `status.json`. `build_result_summary` is planned only when `result_summary.imports` names
a source table or the matrices (decision 3). A table its producer did not write (DRAM-v supplied to
another module) keeps origin `imported`. Commits ad4714c (helper moved, no behaviour change), 7d536a5
(route; CHANGELOG under refactoring, since no value changes), fingerprints, module map.
`tests/test_summary_typed_route.py`: 4 of its 5 tests fail on d05c475; the fifth checks that an
import still takes the old route (true before and after). Fourteen tests that planned or ran
`build_result_summary` for a run without imports now check the same bindings and values on
`publish_typed_summary` (DRAM-v K00002/K00001, feature values `0.5`/`NA` and `0`/blank, origins).

**Harness G1 and replay at 7d536a5.** The harness revision is recorded in the research workspace
(`g1-harness.md`, `g1-replay-adapters.json`): `--copies`, the host_summary, lifestyle_summary,
taxonomy_consensus and IMG/VR-metadata rules, the typed summary as the recipe summary rule, a frozen
release for the methods runs, and the two decision-1 synthetic cases accepted as failing.
Groups synthetic, methods, combined, recipe-plan-gold, solo: 793 equal, 47 changed, 16 declared-new,
nothing missing. Every difference:
- `annotation.tsv`, `sources.tsv`, `status.json`, `abundance.tsv` are byte-equal to D0 in combo/all_modules,
  combo/abundance_summary, both ecology recipes and alone/result_summary.
- `host_coupling*.tsv` (combo/all_modules, both recipes): decision 2, CHANGELOG method change
  (`iphop:default`, CrisprOpenDB `method`, `host_links@1` rows first).
- synthetic: the two D0 tests of the old standalone lifestyle/host writer fail, and the standalone-build
  fixtures write those reports header-only with state `disabled` (decision 1); 3 `methods.md` keep the
  a376ac9 digests (merged main).
- methods: 4 exports keep the a376ac9 digests; combo/all_modules and both recipes add the
  host_summary (recipes: also lifestyle_summary, taxonomy_consensus) paragraph and settings table,
  since those modules are now enabled (decisions 1 and 4), and `export_manifest.tsv` the new hash.
- declared-new: `result_summary/feature*`, `sample_summary/sample_features*`.
`r` (left out of the earlier records) and `archives` fail as at a376ac9: they need private source data
that is not on this machine.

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

Answered 2026-12-21: questions 1 to 4 (decisions 1 to 4 at the top of this file).

3. **Imported tables and matrices in the typed-only world (interface).** `result_summary.imports`
   (written by `init --abundance-dir`, layout import and `extend`) names native tool tables and the four
   abundance matrices. `lifestyle_summary` and `host_summary` read only typed products, and so will the
   summary build once the retained route goes (bar item a). Options: (A) each import becomes a typed
   product of its owner module: a generic rule runs the owner's declared projection on the imported
   table, and the four matrices become an imported `abundance_set@1` with a generated manifest; config
   keys stay and values stay; the largest change. (B) Drop native-table imports: `init`, layout import
   and `extend` write typed products (`inputs.products`); configs written earlier need editing.
   (C) Keep the old calculation for imports for one release. Until answered, a report with an imported
   input keeps the old calculation (C), so `init --abundance-dir` projects still plan.
4. **Consensus taxonomy columns without `taxonomy_consensus` (column meaning, threshold).** The
   retained route derives `consensus_*` in the summary; a typed-only build can take them only from the
   `taxonomy_consensus` product. Options: (A) the run stops (as decision 1) and asks to enable
   `taxonomy_consensus` whenever the summary has taxonomy sources; (B) the columns stay empty when the
   module is off. Either way two settings decide the same IMG/VR rule today:
   `result_summary.extensions.imgvr_identity_percent`/`imgvr_query_coverage_percent` (summary consensus,
   the IMG/VR feature product, `imgvr_comparison`) and `taxonomy_consensus.imgvr_*` (the module). Which
   one owns the thresholds, and is the other removed or required to be equal?
