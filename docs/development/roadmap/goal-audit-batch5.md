# Goal: audit batch 5, V33-V55 before the paper's full ViroStack rerun (drafted 2026-11-19)

Follows `goal-audit-batch4.md`. The audit rows V33-V55 live in the owner's private notes
(`毕设/风险项/10a_ViroStack流程代码审计.md`); progress and the hand-over to the independent re-test go to
`10_ViroStack审计进度.md` in the same folder. On 2026-11-19 the owner chose paper route 2 (everything
after Stage 1 is rerun with ViroStack; Stage 1 and the MAG track are reused), and agreed with Fable,
Codex and Astra on the order: fix what the paper route passes through, accept it with the paper
configuration and a small real-input batch, freeze a paper release, then rerun the paper while the
plugin-style refactor runs on its own branch. Work starts when the owner approves this file; then an
agent works through it without asking again inside the limits below, ticks the boxes in the same
commit as the work, and reports once at the end or at a stop condition.

## Decisions (2026-11-19)

- B5-D1 Order and branches. Until the paper is done, `main` takes bug fixes only. No plugin-style
  interface work in this batch (no caller adapter registry, no generic summary join, no methods hooks,
  no external module directory). The refactor branch is cut from `main` after this batch is merged.
  The paper release is a tag on `main`.
- B5-D2 Paper gate (route 2). Before the paper release is frozen: V33 (with the owner's rule, B5-D3),
  V48, V49, every crash item on a module the paper configuration enables (V34, V37-V40 as P5 finds
  them on the plan), V46, V47 and V53 (the rerun is built up with `extend`), V55 (before any
  `compare`), V52 (before `export` into the paper folder). All of V33-V55 are fixed in this batch;
  gate items go first. If the batch runs long, a non-gate item may land after the freeze, on `main`,
  outside the paper release.
- B5-D3 V33 in two parts. (a) Audit, a bug fix: `pair_ani_audit.tsv` reports coverage of the shorter
  sequence of each pair and marks pairs that pass the thresholds only in the reverse direction.
  (b) Clustering, a research rule the owner decides separately: whether a pair that passes only in the
  reverse direction joins a cluster. Part (b) waits for that answer; its baseline is Codex's 595-pair
  BTOP replay (583 pass, 12 fail) and the 56 reverse-only pairs of the old archive (37 cross old
  clusters, 3 join two old representatives).
  **Decided 2026-11-20 by the owner: keep aniclust's rule.** A sequence joins a centroid only through
  the search with the centroid as query; reverse-only pairs are flagged in `pair_ani_audit.tsv` and
  the methods draft states how many the run had. No clustering change.
- B5-D4 Contracts are tests and acceptance scripts (Codex's review), not a check added to every rule.
  Four contracts, each with fixtures for empty, missing and partly imported input: sequence and
  region identity; sample-to-carrier relation; abundance set and its source (all four matrices from
  one policy, V48); execution status, using the eight public words of `lib/states.py`. `provided`
  means "imported", not a state: `summary/build.py:207` stops writing `provided`/`not_run` as states.
- B5-D5 Every fix declares its intended output changes. A number the fix is meant to change is checked
  against an independent expected value; a result that should not change is compared before and after
  on the same fixture. The declared list goes into CHANGELOG (method changes apart from refactoring)
  and the progress file, so the paper rerun can tell which differences are expected.
- B5-D6 Undefined statistics stay undefined (V41, V35, V43, V55): a correlation without variance, a
  ratio with a zero denominator, or a comparison with no shared samples is written NA with a reason
  column, never 0 or 1. Jaccard of two empty sets is NA. A software convention, stated in the data
  dictionary.

## Tasks

Each task: tests that fail on the goal commit and pass after (shown on the parent tree), one CHANGELOG
entry per audit ID saying which outputs change (B5-D5), plan fingerprints updated only with a stated
reason. Tasks touching the same files run one after another (F5 first; A5 before C5).

- [x] F5 Shared readers: V37 (one FASTA reader that accepts gzip at every entry `init` accepts; the
      same file in both forms gives the same result through the formal entries), V45's multi-value
      cell parser (one ORF with `K00001,K00002` counts two KOs; the same KO on two ORFs counts once
      per vOTU; per-ORF source kept), used by `read_dramv` and the KEGG branch alike.
- [x] K5 Catalog and candidates: V33 part (a), then part (b) after the owner's answer; V50 (a global
      candidate FASTA with no sample attribution adds no sources or evidence per sample row; two
      explicit per-sample FASTAs remain the positive control); V54 (imported clusters and members go
      through the workflow's own membership rules: a duplicate or unmapped member stops with a coded
      error and NEXT step).
- [x] A5 Summary inputs: V48 (one long table uses one abundance set: no import, a complete imported
      set, and a partial import that stops with a coded error); V49 (a disabled sub-feature takes no
      part in input selection; status and table come from the same source; an active sub-feature's
      import priority stays); V36 (`init --abundance-dir` keeps the recipe's other imports); V44
      (external AMG gene tables checked per sample against the shared abundance source); V34 (zero
      representatives, representatives without KO hits and no KO source each finish with their own
      state and a header-only table); B5-D4's `provided` fix.
- [x] R5 Reuse: V46 (reuse compares the inputs each side actually selected, per sample: global to
      per-sample and back, a move with equal content still reuses), V47 (the implementation of shared
      input routing counts as a dependency of every module that uses it), V53 (parameter files are
      compared by recorded content, not path). Uses the identity material runs already record.
- [x] B5 Branch empty states: V38 (DRAM-v context: a sequence below `dramv_min_length_bp` is "context,
      not annotated", the rest completes), V39 (CRISPR: spacers but no viruses, no spacers, viruses but
      no matches), V40 (MAG integration: zero representatives propagate as a state, apart from a
      missing file or mismatched samples).
- [x] M5 MAG and IMG/VR: V51 (one genome list defines both CoverM's input and the delivery; `.fa`,
      `.fna`, `.fasta` all counted), V42 (ANI and admission coverage come from the same de-duplicated
      columns; an all-HSP union, if kept, is a separate column outside the strict admission).
- [x] C5 Compare and export: V35 (report states the diversity table's own policy, shared sample count,
      and whether statistics use shared samples only), V41, V43 (a missing matrix is an error, not an
      empty catalog), V55 (identity from the representative sequences, not vOTU names), V52 (the export
      folder holds exactly the files its manifest lists; a table whose receipt no longer verifies is
      refused).
- [x] P5 Paper-route acceptance, prepared here, run by the owner: (1) the route-2 configuration's
      `check` and `plan` list the enabled modules, and every threshold matches the thesis methods
      (`11_方法选择留档.md`; Stage 2 used candidate tiers 2000 bp / 1 viral gene); (2) the four
      contracts of B5-D4 run as an acceptance script against a finished run directory; (3) a pilot of
      1-2 samples for the owner's private project: `site.yaml` with `run_mode: login-controller`, a
      profile capped at four nodes' cores (`cores`, `jobs`), and the two-sample BWA + CoverM primary
      check against the old catalog. The pilot's steps include stopping the controller once and
      running `resume` on the same login host, so the fallback is tried on this cluster before the
      full run. Written, not submitted.
- [x] Z5 Merge, full `scripts/check.py`, `risks.md`, work plan, the viral_quality default text (it
      claims 1000 bp reproduces the original study; Stage 2 used 2000 bp / 1 viral gene), delivery
      records with commits, tests and declared output changes in `10_ViroStack审计进度.md` for the
      re-test.

## Limits

No server access, downloads, job submission or pushes. No new default and no threshold change except
V33 part (b) after the owner's answer. No plugin-style interface work (B5-D1). No validation layer
inside the rules (B5-D4).

## Stop conditions

- V33 part (b) has no answer yet: finish everything else, leave (b) open, report.
- A fix changes a number on the paper route that its audit row and B5-D5 list do not predict: stop
  that task, record the difference, continue with the others.
- A fix needs a method choice this file does not settle: leave that part, describe it in the report,
  continue. The coordinator records it in `risks.md` and the progress file.
- `scripts/check.py` fails for a reason outside this batch: report it, do not paper over it.
