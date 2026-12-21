# Goal: bring the plugin refactor to its merge bar (2026-12-21)

## The bar (owner decision 2026-12-21, "方案一")

The plugin refactor merges into `main` when:

1. the remaining decoupling **code** and **compatibility** items of
   [goal-decouple.md](goal-decouple.md) are done (or recorded as an owner question / accepted open item);
2. the full local `python scripts/check.py` passes (not `--quick`);
3. the small-data (toy and fixture) acceptance the repository provides passes.

Cluster acceptance is **not** part of this bar. Those items stay open and move to the
post-merge cluster checklist below.

## Items

Merge first:

- [ ] Merge `origin/main` into the branch, keeping main's fixes (DRAM GenBank patch environment,
      vConTACT3 queries without proteins, methods tool versions), moved into the module layout
      where the refactor relocated files. Re-run `plan_fingerprint.py check` and evidence digests.

Code and compatibility items (from goal-decouple.md):

- [ ] AMG summary placement: `amg_summary` or fold into `amg_evidence`; record why.
- [ ] `result_summary` names no module; `build.py` reads only the catalogue plus every
      `votu_features` product (built-in, external, imported) merged by `votu`.
- [ ] `annotation.tsv` is a compatibility view defined by a mapping file in the module directory.
- [ ] Old output paths (e.g. `results/result_summary/lifestyle_by_sample.tsv`) kept one release as
      compatibility copies byte-identical to the new products.
- [ ] Built-in modules use the external-module layout (`skills/virome-maintain/references/adding-a-module.md`).
- [ ] `00_common.R` reader by `product.column` with type checks from `features.columns.tsv`.
- [ ] Regression hunt with `scripts/compare_baseline.py`; every difference explained.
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

## Post-merge cluster checklist (not part of the merge bar)

Owner or groupmates run these on the cluster after the merge:

1. 1-sample timing run of the section under test; extrapolate to the full sample and vOTU count
   and write the estimate down before starting anything longer.
2. Eight-group baseline replay in one go (`scripts/compare_baseline.py`, all groups).
3. Two-sample trial, BWA + CoverM primary, compared with the old catalogue.
4. Stop the controller once, then `resume` the same run.
5. Route-two recipe with the real tools on the cluster.
6. Compare the results with the gold standard; write the differences into the handoff.

## Owner questions

(Added while working; one per line, each with what each option would change.)
