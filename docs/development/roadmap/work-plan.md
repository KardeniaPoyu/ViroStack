# Work plan

Status: plan of 2026-11-16, written after an independent review of the [roadmap](README.md), the
[Snakemake features](snakemake-features.md) page and the [design notes](design-notes.md). It replaces the
earlier "layers 0-3" table. Nothing here is a commitment, and nothing here raises a module's level; what is
verified stays in [evidence](../evidence.md).

The plan is cut into **work packages** (WP) that can each be handed to one working session. Each package has
an owner set of files, its dependencies, the decisions it waits for, and an acceptance check that a session
can run itself. Packages in the same wave do not touch the same files, so they can run at the same time.

## How to read this page

- **Tracks.** *Paper* work (Mock15) has priority; *tool* work stops whenever the paper needs the time.
  Every package ends in a working repository, so stopping after any package is safe.
- **Size.** S: one session, a few hundred lines. M: one or two sessions. L: several sessions or HPC time.
  These are judgements, not measurements. The scarce resource is the owner's review time, listed per package.
- **User steps.** Downloads, HPC submissions, sending data to a model provider, licence and scientific
  choices are the owner's. A package that needs one stops there and asks.
- **Verification words.** "Synthetic" means the local suite or a fixture; "real" means a real tool on real
  data. A package never reports more than it ran.

## Done

Status on 2026-11-16, branch `upgrade/wave-0`. "Done" means implemented and covered by the local suite;
no package below has run on real data or on the HPC, and nothing raises a module's level.

| ID | Package | Evidence and limits |
|---|---|---|
| A0 | Plan fingerprint baseline (42 scenarios incl. DVF, recipe and `paper/mock15`), run by `scripts/check.py`; `extend` reuse compares tool environments, pin files and databases the module map could not read before | `CHANGELOG.md`, [design notes](design-notes.md#1-plan-fingerprint). Not yet run on Linux |
| X0 | Five Snakemake experiments; 9.23.1 versus 9.27.1 local suite | [Snakemake features](snakemake-features.md#experiment-results-2026-11-15) |
| A1 | Project lock `PROJECT/virostack.lock` and dispatch to the locked release; `lock`, `lock --from-run`, `upgrade` | `tests/test_lock.py` (temporary clone, rebuild from commit, dirty checkout refused) |
| A3 | Evidence rows at L3+ bound to execution content; `scripts/evidence_digest.py` in `check.py` (D9: fails on change) | 9 of 10 verified rows bound (`verified/e2e_86599` from run 86599's recorded settings; digests equal at `f01a6ed`); `functional_annotation` an explicit exception; `viral_detection` marked changed by F2 (executed script byte-identical) |
| B1 | Mock15 template (DeepVirFinder path), `expected.yaml` recorded before any run, independent `compare.py` | `examples/mock15/`, `tests/test_mock15_compare.py`; reads not downloaded |
| B3 | Controller pinned to Snakemake 9.27.1 | Suite and fingerprints equal under both versions; plugins resolve; HPC end-to-end **not** repeated |
| C1, C5 | `SUGGEST:` in `status` (schema'd list), `check` and `plan` | Tests per rule |
| D1 | `audit`: five read-only checks with claims in `config/claims/` | Hand-made tables only |
| D2 | `export`: methods, database receipts, audit, product tables with manifest, data-availability stub; methods database table fixed | Hand-made records only; no deposit tables |
| F1 | Licence inventory | [licensing](../licensing.md) |
| F2 | DeepVirFinder script built from the pinned upstream file and a zero-context patch; vendored copy and licence text removed | Patched result byte-identical to the former bundled script (checked with the snapshot of the upstream file) |
| F3 | Prior-art survey | [prior-art](prior-art.md) |
| F4 (prep) | `THIRD_PARTY_NOTICES.md`, [release checklist](../release-checklist.md), registry licence lines, README wording | Owner steps remain (D8, CheckV licence text, tag, Zenodo) |
| Z1 | Agent task suite: six tasks, fixtures, graders, runner notes, ablation procedure | `tests/test_agent_tasks.py`; a first trial on 2026-11-18 (Claude Haiku and Sonnet as subagents, 9 of 12 passes, [results](../agent-tasks.md#first-trial-2026-11-18)); fixtures fixed and tasks 01, 02, 04 rerun with Haiku (3 passes, one after a grader change); the acceptance run with the target model and a second harness is not done (D5) |
| C4 | Thin plugin `plugins/virostack/` (pointer skills; Claude Code manifest and marketplace; Codex `plugin.json`) | `claude plugin validate` passes with warnings (author, icon); Codex not validated |
| R1 | `resume --adopt-release` for unfinished runs; `[method]`/`[operational]` marks in `upgrade` | `tests/test_adopt.py`, `tests/test_lock.py` |
| P1 | `adopt` for an existing folder; project git convention (`run/RUN_NAME` tags) | `tests/test_project_adopt.py` |
| D3 | `crate --run`: RO-Crate 1.1 metadata from the run's records | `tests/test_reporting_tools.py`; since 2026-11-18 a crate of the test fixture passes the required checks of `rocrate-validator` 0.14.0 for `ro-crate-1.1`, `workflow-ro-crate-1.0`, `process-run-crate-0.5` and `workflow-run-crate-0.5` (17 recommended checks remain: author, licence entity, README, URLs); no crate of a real run checked |
| D4 | `sensitivity` (variant configuration) and `compare` (headline comparison of two runs) | Hand-made runs only |
| D5 | `claims --text`: wording stronger than the claims, unknown claim citations | Phrase matching only |
| E1 | Modules added as directories: discovery, defaults, stages, rules, releases; conformance check; example module | `tests/test_module_discovery.py` (copied example planned by a dry run) |
| H1 | mp75 hand-over ([goal](goal-mp75-handoff.md)): `init --from-mp75 --from-stage stage1/stage2`, recipe `mp75-compatible`, stage acceptance records with a gate guard, Slurm guidance (one allocation, groups, arrays) | `tests/test_mp75_import.py`, `tests/test_recipe_mp75_compatible.py`, `tests/test_stage_acceptance.py`, `tests/test_stage_gates.py`; mock mp75 runs only, open points in risks R18–R20 |
| H2 | Generic import ([goal](goal-generic-import.md)): `init --import-layout`, `init --recipe PATH`, databases derived the way `check` finds them; source-workflow layouts and recipes stay outside the repository | `tests/test_layout_import.py`, `tests/test_recipes.py`; fictional layout only |
| H3 | Audit batch 2 ([goal](goal-audit-batch2.md)): DRAM-v `T` on the whole scaffold, AMG tier from gene evidence with CheckV host regions, likely-bacterial carriers kept or excluded, AMG and KO counts per set, empty MAG focus samples and dRep quality removals, public comparison BLAST options, recipe without resources, RefineM audit planned | `tests/test_dramv_transposon_scaffold.py`, `tests/test_amg_tier_evidence.py`, `tests/test_bacterial_carrier_selection.py`, `tests/test_amg_ko_counting.py`, `tests/test_mag_empty_focus_drep_filters.py`, `tests/test_public_catalog_search_evalue.py`, `tests/test_recipes.py`, `tests/test_mag_refinem_audit.py`; synthetic fixtures only, open points in risks R21-R23 |
| H4 | Audit batch 3 ([goal](goal-audit-batch3.md)): unique-column pair ANI as the catalog default, CoverM primary as the abundance default with primary-only breadth_filtered counts, multi-region CheckV parents re-checked per region, KO/KEGG/IMG-VR/host/virus-MAG summaries, MAG function sets and dRep thresholds, CRISPR/SILVA/inStrain/intake/sensitivity/ICTV/functional/microbial/delivery fixes, integration follow-ups | 26 new test files (K1 1, Q1 1, Q2 2, S1 5, M1 4, O1 9, I1 4); synthetic fixtures, BLAST+ 2.16.0 and samtools 1.22 locally for a few; open points in risks R24-R27; the paper's catalog recompute needs a server job |
| H5 | Audit batch 4 ([goal](goal-audit-batch4.md)): second CheckV pass for every cut provirus region, order-sensitive pairs delivered and tested against the clustering, unprefixed abundance matrices carry the default policy, one abundance source for every AMG table, AMG counts and host table by evidence tier, four CheckV region states, PhaBOX family fill, IMG/VR identity from `btop`, ICTV multi-accession cells, MAG annotation set setting, similarity-hit terms with an optional gathering cutoff, one producer state vocabulary, integration follow-ups; server jobs for the paper's catalog written, not submitted | 13 new test files (C1 1, A1 1, E1 4, T1 3, M1 1, O1 2, I2 1); synthetic fixtures, BLAST+ 2.16.0 locally for two; open points in risks R24-R27 |
| H6 | Audit batch 5 ([goal](goal-audit-batch5.md)), before the paper's full ViroStack rerun: pair ANI audit reports the shorter sequence's coverage and reverse-only pairs (clustering rule kept, B5-D3), unattributed global candidates, imported membership rules, gzip FASTA at every shared-reader entry, multi-KO cells per KO, `extend` compares selected inputs, parameter files and input routing by content, legal empty inputs in DRAM-v context, CRISPR and MAG integration, MAG abundance over every suffix, IMG/VR coverage from counted columns, one abundance set per summary table, DRAM-v inputs only from enabled features, public state words, empty KEGG inputs, `compare` by representative sequence with undefined statistics as NA, `export` holding exactly its manifest, `status` resume keeping the run's profile, `verify_contracts.py` | One test file per audit ID (see CHANGELOG entries "goal audit-batch5"); synthetic fixtures and stand-in tools only, independent re-test pending |

**Every package of the current plan is done.** What remains is outside it by the owner's own decisions or
needs the owner in person:

| Item | Why it is not current work |
|---|---|
| B2 Mock15 run on the HPC | Real runs are excluded from the current goal; the download and the submission need the owner's go-ahead (B1 prepared everything) |
| Z1 model runs and rule ablation | Decision D5: run by the owner at final acceptance, with the owner's accounts |
| F4 owner steps (licence D8, CheckV licence text, tag, Zenodo) | Owner decisions and accounts; listed in the [release checklist](../release-checklist.md) |
| E2 RNA-virus module | Its scientific scope, tools and databases are the owner's choice; once chosen it is one directory under `modules/` (E1). Owner decision 2026-12-03: later. The framework is E1 itself (module discovery, [adding-a-module](../../../skills/virome-maintain/references/adding-a-module.md), the copied example module); no placeholder module is added, because a module without a tool would deliver nothing from running one |
| E3 moving the 35 built-in modules into directories | Now planned: see the next phase for pillar 6 below (owner, 2026-11-16) |

Owner decision, 2026-11-16: B2, Z1 model runs and the F4 owner steps are done later; E2 is considered
in the next phase, on its own line of work (they hardly affect each other).

## Next phase: Snakemake features by default (pillar 2)

Added 2026-11-16 at the owner's request. The packages above covered pillar 2 only through `SUGGEST:` lines,
the dry-run fingerprint, the 9.27.1 pin, `localrule` and `benchmark:` in new modules. The class A and B
features of the [adoption table](snakemake-features.md#adoption-table) had no package. These do; none of
them edits a module with a real-tool record unless the package says how that module is re-verified.

| ID | Package | Size | Waits for | Accept |
|---|---|---|---|---|
| S1 (done: `ensure()` and CTX path helpers required; `pathvars` tested and not adopted) | New modules use `ensure()` and `pathvars`: `ensure(..., non_empty=True)` on every output of a discovered module (checksums where an output is deterministic), result, log and benchmark paths through `<results>`, `<logs>`, `<benchmarks>`; the conformance check requires both, the example module and `modules/README.md` show them. First check that workflow-level `pathvars:` reach rules brought in by `include` (experiment 3 tested `module` blocks only) | S | nothing | `tests/test_module_discovery.py` covers a module missing each; fingerprints of the built-in scenarios unchanged |
| S2 | `--generate-unit-tests` from a real run: find out whether the generated tests work with `pipeline.py`-built configuration and Conda environments (untested in experiment 4); if they do, generate them from the Mock15 run and keep the deterministic ones as regression tests, with the nondeterministic outputs listed | M | B2 (a real run) | Generated tests pass on the machine that ran Mock15; the list of excluded rules says why |
| S3 | `ensure()` on built-in modules, one module at a time, only when that module is next re-verified on real data: the rule text changes, so its evidence row is marked changed (D9) until the new run confirms it | S per module | the module's next real run | Evidence row bound again; the run's outputs equal the previous ones |
| S4 | Fewer Slurm submissions: list the short jobs per sample from the 86599 and Mock15 benchmarks, then `localrule` or `group` where the gain is measurable. Operational only (no output changes), marked `[operational]` in `upgrade` | M | B2, HPC time | Job count and queue time before and after on the same input; outputs identical |
| S5 (done: not needed, see [findings](snakemake-features.md#s1-and-s5-2026-11-16)) | `checkpoint`: check whether any step (binning) has an output count unknown before it runs and is worked around today; adopt only where it removes a workaround | S | nothing | A short finding in [Snakemake features](snakemake-features.md); code only if a workaround exists |

`cache: True` (symlinks into a shared directory conflict with product identity) and `report()` (records less
than our provenance) stay out, per experiments 5 and the adoption table. E2, the RNA-virus module, is the
natural first user of S1.

## Next phase: one directory per module, built-in modules included (pillar 6)

Added 2026-11-16: the owner counts pillars 2 and 6 as important and revised the roadmap decision, so
built-in modules may move into `modules/<name>/`, one module per change, with the fingerprint as proof.
Pillar 6 asks for one directory holding a module's workflow, environments, database recipes, tests, skill
fragment and claims; E1 delivered rules, parameters, description and skill fragment only.

| ID | Package | Size | Waits for | Accept |
|---|---|---|---|---|
| M0 (done 2026-11-16) | The fingerprint and the evidence digest identify files by content: `plan_fingerprint.py check` passes a scenario whose only difference is moved files (same content, same jobs apart from paths, same environments), lists the moves and warns about a moved script that uses `__file__`; environments are found by file name; helper imports are followed in module directories too | S | nothing | `tests/test_plan_fingerprint.py` moves every file of `alone/viral_catalog` on paper: content equal, evidence digest equal; a changed file is a difference |
| M1 (done 2026-11-16) | Environments in the module directory (`modules/<name>/envs/NAME.yaml` and pins): `CTX.env` resolves them, environment names stay unique across the repository, and the fingerprint closure, `reuse_equiv.py` (no longer hard-codes `workflow/envs` and `workflow/scripts`; it also missed imported helpers, fixed with it) and the conformance check follow | M | nothing | Fingerprints unchanged; a test module with its own environment plans, reuses and conforms |
| M2 (done 2026-11-16) | Database recipes, tests and claims in the module directory: `claims.yaml` joins `config/claims/`, `databases.yaml` recipes join the shipped registry (a recipe file in the registry format rather than `modules/*/databases.smk` included by `DatabaseSnakefile`: preparation is one generic rule driven by the registry, with locks, staging and receipts, so a separate rule file would bypass them; a module needing a new builder still changes `manage.py`), `smoke.yaml` adds smoke commands, pytest collects `modules/*/tests/`, builder and tool-setup environments are found in module directories (left from M1) | M | M1 | The example module carries a claim and its tests and both are found; it needs no database or own environment, so `tests/test_module_discovery.py` adds a recipe, a smoke file and an environment to a copy and finds each |
| M3 (done 2026-11-16) | A built-in module may live in a directory: discovery accepts built-in names from `modules/` (fixed order kept from `BUILTIN_MODULES`), the module map and the evidence table attribute its rules (and the module map lists tests in `modules/<name>/tests/`), releases and the published schema still list it. Its rules move to `modules/<name>/rules.smk` and are included at its entry in the Snakefile's `RULE_FILES` (`control/modules.py` `rule_paths`; both places or neither is `CFG017`). Its parameter template stays `config/modules/<name>.yaml` (`init`, `config/config.yaml`, `diagnose`, `lock` and `adopt` read it there), its stage stays in `config/stages.yaml`, its methods sentence in `control/methods.py` and its level in the evidence table; `module.yaml` holds only `name` (and `stage`, which must agree), and the conformance check does not apply the added-module rule checks to its unchanged rules | M | M1 | Done in a scratch checkout with `gene_sharing` (bound evidence row): fingerprints 41 of 43 identical and 2 differing only by the new hashes of `control/` files changed here; the rule file is not itself in a fingerprint (its content reaches it through the commands), so `alone/gene_sharing` was identical, not "moved"; evidence digests 9 of 9 equal; the module map changed only in the rule file path. `tests/test_builtin_module_dirs.py` repeats the move in a copy |
| M4 (done 2026-11-16) | Reuse (`reuse_equiv.code_reasons`), adoption and the upgrade report treat a file that only moved (same content, old path gone; `control/release.py` `moved_files`) as unchanged, so a move does not force recomputation (owner, 2026-11-16) | S | M3 | A source release that recorded a rule file elsewhere is reused and the move listed; a copy whose old path exists is still refused; adoption with a moved rule file of a module with products is accepted; the upgrade report lists the move once |
| M5 (done 2026-11-17) | The reuse check compares a module's own rule blocks and the shared blocks next to them instead of whole rule files, so cutting a module out of a shared file (batch 2) keeps its finished runs reusable and a change to one module no longer refuses its file neighbours (owner, 2026-11-17) | S | M4 | A source release whose viral_catalog block sits in another file is reused; an edited own block or an added import is refused; an edit to catalog_quality's block does not refuse viral_catalog |
| E3 (batch 1 done 2026-11-17: 15 modules, one commit each, rule text byte-identical to before the batch; batch 2 done 2026-11-17: 10 modules cut out of 5 shared files, rule text identical apart from copied headers; batch 3 done 2026-11-17: the 5 extension and 5 MAG modules cut from the end of their files after one reorder of mag.smk; all 35 moved) | Move the 35 built-in modules, one per change: first modules at `<=L2`, verified ones after; each change is a pure move (no `ensure()` or other edits in the same change), recorded as refactoring in CHANGELOG. Decided (owner, 2026-11-16): rules only, scripts stay in `workflow/scripts` (moving them edits `CTX.script` calls; a later round may do it); reuse across moves by M4. Batch 1: the 15 modules with a rule file of their own, whole-file moves, with the concatenated rule text Snakemake reads byte-identical before and after. Batch 2: the 10 modules of `reads`, `viruses`, `catalog`, `evidence` and `annotation.smk` (its shared `dramv_flag_correction` stays), cut in file order so the definition order is kept, imports copied; proof by fingerprints and evidence digests. `extensions.smk` and `mag.smk` (10 modules, shared preamble code, interleaved MAG blocks) are not moved in E3; decided after batch 2 | S per module | M3 | Every scenario "same content, files moved"; evidence digests equal; every `__file__` warning resolved |

Then S3 (`ensure()`, `benchmark:` on built-in modules) runs per module in a later change. Open risks: [risk register](risks.md). To check first:
whether adding `benchmark:` or `ensure()` changes the evidence digest at all (the digest covers rule,
wildcards, command and environments, not benchmark files or output flags), so the D9 check would not fire.

## Ideas, not planned

**Run cost reference (public benchmark).** Owner, 2026-11-16: worth thinking through, not committed. Data
differ between groups, and so do requested cores, memory, storage and schedulers, so neither a single number
nor a conversion to core-hours per Gbp describes a tool: more cores often make a step slower (data exchange,
I/O, memory bandwidth, single-threaded phases). What a record would need: per job the tool and version,
database and version, input size, requested and used cores and memory (CPU efficiency), wall time, I/O, the
storage kind (node-local or network) and the hardware class; ideally the same input at several core counts,
which shows a tool's useful range. Sources without editing verified rules: Snakemake logs (start and finish per
job, already parsed by `progress.py`) and Slurm `sacct`; `benchmark:` files once S3 adds them. Presentation to
think about: per-tool scaling curves with the useful range marked, "requested versus used" per step, a run
timeline by stage; ranges with the number of runs behind them, never one number.

## Next phase: being found (GEO)

Added 2026-11-16 at the owner's request: someone who asks an AI assistant for a virome pipeline should find
ViroStack, see quickly that it fits and what it covers, and star it. Effective only once the repository is
public (with the paper, F4); G1 to G3 can be prepared before that. Public wording follows the claims table and
the words to avoid in the [prior-art survey](prior-art.md); visible evidence levels are part of the pitch.

| ID | Package | Waits for | Accept |
|---|---|---|---|
| G1 (drafted 2026-11-18: first screen, FAQ and comparison table in README; waits for the owner's read and the survey's "Before release" re-check of release dates) | README first screen in the words people ask with ("virome pipeline", "viral metagenomics Snakemake", "vOTU abundance", "phage host prediction"): one sentence, a "what it does" list from reads to catalog, abundance, hosts and functions, and who it is for; a FAQ whose headings are questions; a fair comparison with the neighbours in the survey (VirMake, ViWrap, What the Phage, Hecatomb and others: what each suits) | F3 (done) | Read by the owner; no word from the avoid list |
| G2 (prepared 2026-11-18: `mkdocs build --strict` passes locally and as a CI job, landing page, page descriptions, `docs/llms.txt`; publishing waits for the public repository) | Documentation site published from `mkdocs.yml` (GitHub Pages) with a description per page, a sitemap and an `llms.txt` (an emerging convention, not a standard) pointing to the quick start, module list and FAQ | repository public | Site builds in CI; pages reachable without JavaScript |
| G3 | An overview figure (stages and modules, reads to results), a small demo dataset that runs in minutes, and a short recording of `status` and `SUGGEST:` | B2 for real numbers; figure can start now | Demo runs on a laptop in the stated time |
| G4 | Registries at release: GitHub topics (virome, viral-metagenomics, snakemake, phage, bioinformatics-pipeline), the Snakemake Workflow Catalog (check its repository requirements first), WorkflowHub (with the RO-Crate), bio.tools, Zenodo DOI and `CITATION.cff` | F4 | Each entry live and pointing to the tagged release (owner's accounts) |
| G5 | Preprint with the paper; README and site cite it | paper | DOI in README badges |
| G6 | Findability check: the same few questions asked to several assistants with web search before and after release; record whether and how ViroStack appears. Announcements on community forums are the owner's to post | G1 to G4 | A dated table of answers |

## Decisions

Decided by the owner on 2026-11-16 unless marked otherwise.

| ID | Decision | Outcome | Gates |
|---|---|---|---|
| D1 | Where the project lock lives and when it is written | `PROJECT/virostack.lock` (JSON, committed with the project); written by `init`, and by the first `run` of a project that has none (one line says so) | A1 |
| D2 | Projects that already have runs but no lock | Today's behaviour with a notice; `lock --from-run RUN` pins the release that run used | A1 |
| D3 | Scope of "no third-party redistribution" | Fetch at a pinned commit only what may not be redistributed (DeepVirFinder, USC-RL); keep permissive helpers (CheckV ANI scripts, FAPROTAX `collapse_table.py`) with their notices once F1 confirms their licences | F1, F2 |
| D4 | Detectors for Mock15 | DeepVirFinder first, stated as such; VIBRANT and VirSorter2 join after the owner describes the VIBRANT database issue, as a separate run | B1, B2 |
| D5 | Agent task suite | Deferred: built and run at final acceptance together with the test samples, not now | Z1 |
| D6 | Plugins | None for now; `skills install` pointer skills stay. Revisit at release | later |
| D7 | New in-repository modules | `include` of discovered `modules/*/rules.smk`, so they read `CTX` like the existing 35; Snakemake `module` only for isolated third-party code (chosen by the reviewer at the owner's request) | E1 |
| D8 | Repository licence and copyright of migrated code | Leaning MIT for own code; decided before release, after the journal's software policy and the ownership of migrated code are confirmed | F4 |
| D9 | Evidence check when a verified module's content changed | Fail, with a message saying how to mark the row ("verified at X; execution content changed since") | A3 |

## Waves

```text
Wave 1 (start together)   A1 lock   A3 evidence digest   B1 Mock15 preparation   C1 status SUGGEST
                          F1 licence inventory   F3 prior-art survey
Wave 2 (after A1)         B2 Mock15 run*   B3 Snakemake 9.27 pin*   C5 SUGGEST in check/plan   D1 audit
Wave 3 (after B2 and D1)  D2 submission export   F2 DVF fetched at a pinned commit
Final acceptance          Z1 agent task suite and rule ablation, with the test samples
Wave 4 (release)          F4 public release with the paper
Next phase (pillar 2)     S1, S5 done 2026-11-16; S2 and S4 after B2;
                          S3 per module at its next real run
Next phase (pillar 6)     M0-M4 done 2026-11-16, M5 2026-11-17; E3 done 2026-11-17 (all 35 modules); open goal: goal-pillar6-finish.md (chunking kit, surveys, timing, skills)
Next phase (GEO)          G1 drafted and G2 prepared 2026-11-18; G3 before release; G4-G6 at release
Later, on demand          C4 plugins, E1 module discovery (when the first new module exists), E2 RNA-virus
                          module, D3 RO-Crate, D4 sensitivity, D5 claim-bound reporting, E3 legacy migration
* needs an owner step (download, HPC submission)
```

Paper track: B1 → B2 (with A1 so the paper run is locked) → D2. The rest can pause. Wave 1 has six
packages with disjoint files; they can start as six sessions at once.

### Files shared across packages

These files are edited by several packages. Sessions append and the merge keeps both sides:

- `CHANGELOG.md`: one entry per package, method changes separate from refactoring.
- `workflow/scripts/control/errors.py` (new codes) and the generated `docs/usage/errors.md`: regenerate after
  a merge with `python scripts/generate_error_docs.py`.
- `docs/development/module-map.md`: regenerate with `python scripts/module_map.py`.
- `tests/fingerprints/`: a package that changes a plan updates the baseline and says why; two such packages
  are merged one after the other, rerunning `plan_fingerprint.py check` in between.
- `scripts/pipeline.py`: only A1 edits it in wave 1. C5, D1 and D2 edit it after A1 is merged.

## Rules for every working session

Paste these with each brief.

1. Read `AGENTS.md` and `skills/virome-maintain/SKILL.md` first; follow them.
2. Work in your own worktree and branch. Commit to that branch without any AI attribution line; never push.
3. Ask the owner before downloading, submitting or cancelling jobs, sending data anywhere or deleting results.
4. A fix comes with a test that fails without it. Run `python scripts/check.py` before the last commit.
5. Do not edit a module with a real-tool record (see [evidence](../evidence.md)) unless the package says so.
   If `plan_fingerprint.py check` reports a difference you did not intend, stop and explain it.
6. Report what you ran and what you only checked on paper. Do not write "verified" for anything you did not run.

## Wave 1

### A1 Project lock and dispatch (M, review 2-3 h)

**Why.** `scripts/pipeline.py:590-594` freezes whatever is checked out when the checkout has no
`release.json`, so a new run of an old configuration, `plan`, `check` and `extend` use the code pulled
last. `resume` is already protected by the run identity (`IDN002`).

**Do.**

- New `workflow/scripts/control/lock.py`: read and write the lock (D1 location) with `schema_version`,
  `release_id`, `git_commit`, `snakemake_version`, `created` and a list of accepted upgrades. Refuse to
  write a lock from a checkout with uncommitted changes under the release roots.
- At the very top of `scripts/pipeline.py`, before any `control` import (line 55 runs code at import), find
  the lock by walking up from `--config`. If the running checkout is not the locked release, `os.execv` the
  locked release's `scripts/pipeline.py` with the same arguments; an environment variable prevents a loop.
  Frozen releases already work as entry points (`docs/usage/running.md:65`).
- If the locked release directory is missing (another machine, cleaned `.workflow/`), rebuild it from
  `git archive <git_commit>` with `create_release` and check that the id matches; otherwise stop with a code
  and a NEXT line.
- Warn when the running Snakemake differs from the lock's.
- Commands: `lock --config C` (write), `lock --from-run RUN` (D2), `upgrade --config C` (show the effective
  configuration difference between the locked and the current release, and the changed files grouped by
  module; `--accept` rewrites the lock and records it).
- `init` writes the lock (D1). Error codes in `errors.py`; usage docs; `skills/virome-use` references
  `tracking-a-project` and `configuring`.

**Do not.** Store the expanded configuration in the lock (each attempt already records
`effective-config.json`); change how the run identity is computed; dispatch `status`, `methods` or
`diagnose` (a later small package can send them to the run's recorded release).

**Files.** `scripts/pipeline.py` (top and new subcommands), `workflow/scripts/control/lock.py`,
`workflow/scripts/control/errors.py`, `docs/usage/`, `skills/virome-use/references/`, `tests/test_lock.py`.

**Accept.** A test with a temporary clone: project locked at commit X; a new commit in the clone changes a
module default; `plan` and a new `run` (dry) from the clone use release X and record its id; deleting the
release directory and rerunning rebuilds the same id; a dirty checkout refuses `lock`; `upgrade` lists the
changed default. `check.py` passes.

### A3 Evidence bound to execution content, light version (S-M, review 1 h)

**Why.** Evidence rows stay true only while nobody edits the module. On 2026-11-16 the files of the seven
modules with real-tool rows were unchanged since `f01a6ed` (run 86599), but nothing checks it.

**Do.**

- Add an `Execution content` column to the evidence "By module" table for rows at L3 or above: the scenario
  that reproduces the verified configuration and a short digest of that module's jobs in it (commands,
  environments, code and environment hashes of the module's rules only).
- A scenario per verified configuration: `verified/viral_detection_dvf` exists; add `verified/e2e_86599`
  from that run's effective configuration (ask the owner for the module selection and parameters from
  `provenance/attempts/*/effective-config.json`; no paths or data are needed).
- Compute the digests at `f01a6ed` too: a `git worktree` of that commit with today's
  `plan_fingerprint.py` and `module_map.py` copied into its `scripts/`; the digest must equal today's, or
  the row must say what changed.
- `scripts/module_levels.py` keeps reading the Level column; a new check (in `check.py`) recomputes the
  digests and fails or warns per D9.

**Files.** `docs/development/evidence.md`, `scripts/module_levels.py` or a new `scripts/evidence_digest.py`,
`scripts/plan_fingerprint.py` (new scenario, digest helper), `tests/`, `tests/fingerprints/`.

**Accept.** Changing a verified module's script in a copy makes the check report that row; changing an
unverified module does not. `check.py` passes.

### B1 Mock15 preparation (M, review 2 h; owner step at the end)

**Why.** The paper validates on the public Mock15 mock community (Cook et al. 2024,
doi 10.1099/mgen.0.001198; ENA ERR10359658) instead of rerunning the study.

**Do.**

- `examples/mock15/`: a project template for the DeepVirFinder path (D4 decides whether VIBRANT and
  VirSorter2 join), `samples.tsv` naming the ENA run, and a README with the exact owner steps (download,
  database registration, submission).
- Read the paper's truth tables and record **before any run** the expected results and tolerated ranges in
  `examples/mock15/expected.yaml` (which genomes should be recovered, completeness classes, abundance
  rank order), each with its source table.
- An independent checker, `examples/mock15/compare.py`, that scores a finished run against
  `expected.yaml` without importing workflow code; unit tests on hand-made tables.
- Add a `paper/mock15` fingerprint scenario from the template.

**Owner steps.** Approve the read download (state its size first) and the HPC submission. Then B2.

**Files.** `examples/mock15/`, `tests/test_mock15_compare.py`, `scripts/plan_fingerprint.py` (scenario
only), `tests/fingerprints/`.

**Accept.** `compare.py` passes its tests; `pipeline.py check` on the template reports only the missing reads
and databases; the expected ranges cite their tables.

### C1 SUGGEST in `status` (S, review 1 h)

**Why.** Suggestions printed by the tool reach every harness and model; a skill sentence does not.

**Do.**

- Add `suggestions` to the status report and its schema (`status_schema.py`, regenerate
  `docs/usage/status-schema.md`): a list of at most two items with `rule`, `command`, `why` and
  `read_only`. Text output prints them as `SUGGEST:` lines after `NEXT:`.
- Rules only for commands that exist today: after a succeeded run, `methods --run RUN`; when the user is
  about to rerun a finished run with more modules, `extend --from-run`; when the checkout changed since the
  run, resume from the run's frozen release. No suggestion when `next` says stop or ask.
- `skills/virome-use/references/monitoring.md`: relay each SUGGEST line as a question; run read-only
  `pipeline.py` subcommands directly; ask before anything else.

**Do not.** Edit `scripts/pipeline.py` (C5 does `check` and `plan` after A1); suggest Snakemake commands
against a run directory (lock behaviour unverified); suggest commands that do not exist yet.

**Files.** `workflow/scripts/control/status.py`, `workflow/scripts/control/status_schema.py`,
`docs/usage/status-schema.md`, `skills/virome-use/references/monitoring.md`, `tests/test_status*.py`.

**Accept.** One test per rule, including "no suggestion when next is stop"; JSON validates against the
schema; `check.py` passes.

### F1 Licence inventory (S, review 1 h, then D3 and D8)

**Do.** `docs/development/licensing.md`: every third-party file, model and database the repository
contains or tells users to fetch (`workflow/scripts/vendor/{deepvirfinder,checkv,faprotax}`, DVF models,
registry resources such as KEGG through DRAM-v and eggNOG), with its upstream, licence text location,
whether redistribution is allowed and the proposed action. Read the actual licence files; mark what could
not be confirmed. Note that `LICENSE` currently says clearance is pending.

**Files.** `docs/development/licensing.md` only.

**Accept.** Every vendored file and registry resource appears once; every "allowed" cites a licence text.

### F3 Prior-art survey (S-M, review 1-2 h)

**Do.** `docs/development/roadmap/prior-art.md`: tools and papers by claim area: project and version pinning
(for example `snakedeploy deploy-workflow --tag`), module conformance (nf-core template and lint), run
provenance export (Workflow Run RO-Crate implementations), virome pipelines (for example VirMake, ViWrap,
What the Phage, Hecatomb), result audit and reporting standards (MIUViG), agent-operable workflows. For each:
what it does, citation, and what that means for our wording. End with the claims we can make and the words
to avoid ("first", "unique") until the survey supports them.

**Files.** `docs/development/roadmap/prior-art.md` only.

**Accept.** Every entry has a source link read during the survey; the claims section names its evidence.

## Wave 2 (after A1 is merged)

### B2 Mock15 run and comparison (L, owner HPC time)

Run the B1 template under the project lock on the HPC, then `compare.py`. Record the release id, lock,
database receipts and the comparison in `evidence.md` (scientific comparison, L6 candidate for the modules
it exercises) only after the owner reviews the result. Differences from `expected.yaml` are reported, not
tuned away.

### B3 Snakemake 9.27 pin (S, owner HPC time)

Rerun the HPC end-to-end test on 9.27.1, then move the pin in `workflow/envs/controller.yaml`, regenerate the
fingerprint baseline under the new version, and record it in `CHANGELOG.md` as a controller change.

### C5 SUGGEST in `check` and `plan` (S)

Same rules as C1. `check` writes JSON to stdout, so suggestions go into that JSON and, as text, to stderr;
`plan` prints Snakemake's output on stdout, so its suggestions go to stderr. Add a lock-related rule ("no
project lock; `lock --config C`").

### D1 Result audit, first checks (M)

`pipeline.py audit --run RUN`: read-only checks over product tables, each printing a finding, its evidence and
suggested wording: non-viral sequences in the vOTU set (from `contamination_flags`), prophage reads counted
with their hosts in total-DNA data, unclassified fraction, replicate count. `claims.yaml` for the viral
catalog and abundance product types. Accept: hand-made tables per check (positive, negative, empty), then the
Mock15 run.

## Wave 3

- **D2 Submission export (M).** Software and database table from the run's records (extend `methods`),
  data-availability stub, supplementary tables; deposit tables only after the current MIUViG/MIxS field
  requirements are confirmed and cited.
- **F2 DeepVirFinder fetched at a pinned commit (M, needs D3, F1).** Register the script like `dvf_models`:
  upstream `secdio/DeepVirFinder_protocol` at `6bc7895…`, our two changes as a patch file, content checked
  against today's bundled `dvf.py` (identical bytes after the patch). This touches a verified module: the
  fingerprint will differ only in the script path, and the evidence row must be updated with that
  explanation. Remove the vendored copy only after the check passes.

## Final acceptance (with the test samples)

### Z1 Agent task suite and rule ablation (M-L, owner runs the models)

**Why.** The acceptance standard is a DeepSeek-V4.x-flash-class model completing tasks in any harness.

**Do.**

- `.test/agent-tasks/`: six tasks with synthetic fixtures only: diagnose a failed run (existing
  `tests/fixtures/snakemake9_failed.log` style), resume an interrupted run, explain a `status` report, add a
  module to a finished run, write the methods files, answer a `SUGGEST:` line. Each task has the prompt,
  a setup script, a grader that inspects files and the commands used, and a list of forbidden actions.
- A runner description per harness and a results template. Models and harnesses are chosen then (D5);
  only the owner sends fixtures to a model provider.
- Ablation: run the suite with groups of defensive skill rules removed; keep a rule only if removing it
  changes outcomes. Rules that protect data or prevent sending it out stay regardless.

**Files.** `.test/agent-tasks/`, `docs/development/agent-tasks.md`.

**Accept.** Each grader passes on a hand-written correct transcript and fails on a wrong one; the target
model passes the suite in the chosen harnesses.

## Wave 4: public release (with the paper)

- **F4 (M).** Licence file per D8, `THIRD_PARTY_NOTICES`, README wording from F3, release gates in
  [evidence](../evidence.md#release-gates), a tag, a Zenodo deposit with `CITATION.cff`, plugin marketplace
  entries pinned to the tag.

## Later, on demand

### C4 Plugins (done 2026-11-16 as a thin plugin; notes kept)

Thin adapters whose only skill is a pointer to the project's locked release (D6):

- Claude Code: `.claude-plugin/plugin.json` (only `name` is required) and a root `.claude-plugin/marketplace.json`
  (`name`, `owner`, `plugins`; entries pinned by `sha`). Optional SessionStart hook running `skills status`;
  nothing may depend on it. Accept: `claude plugin validate --strict` passes.
- Codex: root `plugin.json` with the Agent Plugins schema and a repository marketplace
  `.agents/plugins/marketplace.json` (entries need `policy` and `category`); no hooks (hooks work only in
  manually installed desktop plugins, after the user trusts them, and bar the public directory).
- DeepSeek Harness: no plugin; it reads `AGENTS.md`. Record that in the acceptance results.
- Fix `skills install` targets if `~/.codex/skills` is not a documented Codex location.

Then run the Z1 suite through each install path.

- **E1 Module discovery (L, needs D7).** Discover `modules/<name>/` (rules, config template, environments,
  database recipes, tests, skill fragment, evidence row) and feed every place that lists modules today:
  `control.config.MODULES` (19 files use it), `config/stages.yaml`, `config/reuse.yaml`, `methods`, the
  evidence table and `module-map.md`. Conformance check. Start only with the first real new module.
- **E2 RNA-virus module.** The first module built in the new layout; scientific scope is the owner's.
- **D3 RO-Crate export.** Workflow Run Crate from existing records, validated with the official profile.
- **D4 Sensitivity, D5 claim-bound reporting, E3 legacy-module migration, Snakemake caching, `--archive`.**

## Acceptance suite (revised)

1. `plan_fingerprint.py check` passes in `check.py`, or each difference is explained in the change (A0).
2. After an upstream commit, a locked project's new run records the locked release id, and the release is
   rebuilt from its commit on another machine (A1).
3. Every evidence row at L3 or above has an execution-content digest that matches, or says what changed (A3).
4. Mock15 results fall within the ranges recorded in `expected.yaml` before the run, or the difference is
   reported (B2).
5. The agent task suite passes with the target model in the harnesses chosen at final acceptance (Z1).
6. When plugins are built: `claude plugin validate --strict` passes and the Codex marketplace installs the
   plugin (C4, deferred).
7. A module is added by creating a directory only, and the conformance check fails a module that lacks a log,
   benchmark, pinned environment, skill fragment or evidence row (E1).
8. The run crate passes the official validator for its profile (D3). Met on the test fixture 2026-11-18
   (required checks); repeat on the first real run.
