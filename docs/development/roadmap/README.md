# Roadmap and decision record

Status: discussion record of 2026-11-15, not a commitment. It exists so that a new session (human or
AI) can continue without the chat. Companion pages: [Snakemake features](snakemake-features.md) and
[design notes](design-notes.md). Verification claims about the code stay in
[evidence](../evidence.md); nothing here raises a module's level.

## Mission

ViroStack should be the **entry point of a virome research project**, not only a pipeline. Ad-hoc
bioinformatics projects drift into dirty directories, poor commits, unversioned code and databases,
and improvised result exports, and AI assistants then spend most of their effort cleaning up. ViroStack
takes over the project skeleton (layout, configuration, versions, runs, exports) so that users get good
practice and Snakemake's advanced features without having to know them, while keeping their freedom:
native Snakemake keeps working and every convention has an escape hatch.

Pillars, in the order they should be built:

1. **Frozen, lockable execution.** Pulling an upstream update never changes how an existing project
   runs ([design notes](design-notes.md#2-project-lock-and-dispatch)).
2. **Advanced Snakemake features used by default**, surfaced to users by the tools themselves
   (`SUGGEST:` lines), not by hoping a model remembers them.
3. **Evidence that follows what executes**, so refactoring does not erase verification and edits do
   not leave stale claims.
4. **Submission-ready export**: RO-Crate run package, software table, methods text, deposit tables.
5. **Auditable virome conclusions**: result audit, sensitivity analysis, claim-bound reporting.
6. **Pluggable modules**: one directory per module (workflow, environments, database recipes, tests,
   skill fragment, claims), with a conformance check.
7. **Any agent harness**: one source of truth (`AGENTS.md` and `skills/`); a DeepSeek-V4.x-flash-class
   model (treated as Sonnet-5-class, 1M context) is the acceptance standard. The skills are then
   packaged as thin plugins for Claude Code, Codex and DeepSeek Harness
   ([design notes](design-notes.md#10-plugin-packaging)).

Novelty is claimed at the system level (project lifecycle, auditability), not as a new algorithm. No
literature or tool survey has been done; one is required before any public claim of uniqueness.

## Decisions

### Decided

- No tool paper. The repository is released alongside the research paper; the licence follows the
  target journal's software policy.
- Refactoring is acceptable if the executed behaviour is provably unchanged (plan fingerprint,
  [design notes](design-notes.md#1-plan-fingerprint)). Legacy modules do not have to move.
- Additive first. A module with a real-tool record is not edited without a reason.
- Upstream updates must not change how an existing project runs (project lock and dispatch).
- Validation uses public experiments, not a rerun of the maintainer's own study. First candidate:
  the Mock15 mock community (Cook et al. 2024, doi 10.1099/mgen.0.001198; ENA ERR10359658) with its
  published truth tables. Consequence for the paper: describe the study's workflow and parameters as the
  default configuration with differences listed in the changelog; do not write that the results were
  produced by ViroStack unless a rerun confirms it.
- Third-party code is not redistributed. The DeepVirFinder script (`workflow/scripts/vendor/deepvirfinder`)
  will be fetched from its pinned upstream commit and registered as a resource, like its model weights,
  with our two changes kept as a separate patch or sent upstream. The mechanism waits for the module
  layout and resource registry work in this roadmap; until then the vendored copy and its licence file stay.
- Skills and database-install skills are maintained by hand; the conformance check only verifies that
  each module ships them.
- Defensive agent instructions inherited from earlier harnesses are tested by ablation during
  acceptance (keep a rule only if it changes outcomes); rules that protect user data or prevent
  sending data out stay regardless.
- Proactive tool use is built into tool output (`SUGGEST:`). Read-only suggestions may be run directly;
  anything that changes state is offered as a question first.
- Unit-test generation (`snakemake --generate-unit-tests`) is allowed; its risks go in a risk record
  ([snakemake-features](snakemake-features.md#risk-record)).
- **When an advanced Snakemake feature is adopted and verified, add it to the README Highlights in the
  same change.** Do not list features that are not yet used; the README must stay truthful.

### Open

- Mock15 depends on a decision about the VIBRANT database (existing HPC copies were recorded as
  incomplete). The owner reports an upstream issue that makes installation fragile and will describe it;
  until then only the DeepVirFinder path can run.
- Repository licence: leaning towards MIT (own code only). A non-commercial licence such as USC-RL was
  considered and rejected for our own code: it names USC as licensor, is not OSI approved, and would not
  grant any right to redistribute third-party files. Using DeepVirFinder keeps its own non-commercial
  terms for whoever runs it; the module guide should say so. Confirm the journal's software policy.
- Order of the innovation pieces. Proposal: result audit, then submission export, then sensitivity,
  then claim-bound reporting.
- Project layout and git conventions that `init` and `adopt` enforce.
- Policy for third-party modules (proposal: resolved to a commit and vendored into the release at
  freeze time; never fetched at run time).
- Standards for deposit tables (for example MIUViG, MIxS): confirm the current requirements before
  implementing.
- Plugin formats: Claude Code, Codex and DeepSeek Harness manifests were learned from secondary
  sources and have changed during 2026; read the official documentation before building.
- Time budget, and whether a real second user exists soon.

### Deferred

Sensitivity analysis, claim-bound reporting, migrating legacy modules to the new module layout,
Snakemake between-workflow caching, converting existing rules to wrappers, `--archive` and
`--containerize`.

## Layers and effort

Rough estimates, probably within a factor of two either way; they are judgements, not measurements.
"New output" is what gets written (code, tests, docs). "Processed" is the total the model reads and
writes over a session, mostly repeated reading of files already seen.

| Layer | Content | New output (tokens) | Processed (tokens) |
|---|---|---|---|
| 0 | Five small experiments ([features](snakemake-features.md#experiments-before-design)) | 30-50 thousand | 1-2 million |
| 1 | Plan fingerprint, project lock and dispatch, RO-Crate export | 200-400 thousand | 10-20 million |
| 2 | `ensure()`, `--list-changes` integration, unit-test generation, `benchmark`, `SUGGEST:` | 150-300 thousand | 8-15 million |
| 3 | Module layout, discovery, generators, conformance check, templates, agent task suite | 300-600 thousand | 20-40 million |
| optional | Moving the existing 35 modules to the new layout | 100-200 thousand | 10-18 million |

Layers 0-3 together: about 0.7-1.4 million new tokens and 40-80 million processed. Not included: HPC
compute and human review time. The biggest uncertainty is how many debugging cycles Snakemake
behaviour needs.

Each layer must end in a stable state: stopping after any layer leaves a working repository.

## Acceptance suite

1. Plan fingerprints are identical before and after every refactoring step (or each difference is
   explained).
2. An old project that pulls newer upstream code and reruns its configuration gets the same plan
   fingerprint.
3. A toy module (and later an RNA-virus test module) is added by creating a directory only, with zero
   changes to core code.
4. The exported run crate passes the official validator for its profile.
5. An agent task suite passes with the target model in at least two harnesses: add a module, diagnose a
   failed run, resume an interrupted run, explain `status`, export the reproducibility package,
   respond to a `SUGGEST:` line.
6. The conformance check fails a module that lacks a log, benchmark, pinned environment, skill
   fragment, or evidence record.
7. Mock15 regression: expected versus observed results stay within ranges recorded in advance.
8. A minimal plugin in each of the three harnesses loads the pointer skill, and the agent task suite
   passes through that install path.
