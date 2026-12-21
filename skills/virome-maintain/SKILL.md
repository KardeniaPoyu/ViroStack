---
name: virome-maintain
description: Maintain or repair this ViroStack repository, including configuration/output interfaces, tool or database adapters, regression tests, immutable HPC patch releases and upstream contributions. Use for implementation changes rather than routine project configuration.
---

# Maintain ViroStack

This skill is for changing the workflow itself: rules, scripts, module templates, control code,
tests, and patch releases. Running a user's project belongs to [virome-use](../virome-use/SKILL.md).

## How to work

1. Bind to the checkout you change. Run `git rev-parse --show-toplevel` and confirm it is this
   repository (a release without `.git` can resolve to a parent repository). Run `git status`
   and keep other people's uncommitted work.
2. Find the module in the [module map](../../docs/development/module-map.md). Read only the files
   listed for it; a module's own files are in `modules/NAME/`, shared code in `workflow/rules/`.
   `python scripts/module_conformance.py --impact NAME` prints what a change of it reaches and what
   it leaves untouched (`--json` for a program).
3. Classify the change before editing:
   - Refactor: same computation, same identifiers, same outputs.
   - Defect fix: needs a stated expected behaviour and a test that fails without the fix
     ([testing](references/testing.md#regression-tests-for-fixes)).
   - Method or interface change: tool/database/model version, threshold, candidate merging,
     sequence IDs, field meaning, evidence state, config key or default. Give it a `CHANGELOG.md` entry
     and its own commit, apart from refactoring.
4. Open the one reference from the table below. Follow its steps in order.
5. Run the checks the [verification toolbox](references/verification-toolbox.md) names for the change,
   then [testing](references/testing.md); report exactly what was verified.
6. After any failure, yours included, check whether a skill, document, error message or missing check
   led to it. Correct that in the same change. A rule a program can check goes into a check, not into text.

## How the code is organised

- Snakemake owns the DAG, scheduling and retries; dependencies are rule `input:`/`output:` only,
  with no second scheduler, job loop or polling service.
- Each module is a directory `modules/NAME/` (rules, optional environments, scripts, claims, recipes,
  tests); its rules and targets sit inside `if CTX.enabled('NAME'):`, so a disabled module cannot run.
- Snakemake already does scheduling, multi-node jobs, splitting, retries and timing; check
  [snakemake-features](references/snakemake-features.md) before writing a mechanism.
- Defaults live only in `modules/NAME/config.yaml`; code reads `settings['key']`, so a missing key
  fails loudly instead of silently using a second default.
- Outputs, markers and receipts come from real runs, and checks are fixed rather than relaxed:
  downstream users trust them.
- Running jobs keep their frozen release; a code change means a new release and a new run.
- A changed module default applies to new runs only and gets a `CHANGELOG.md` line
  ([adding-a-module](references/adding-a-module.md)).
- Tool versions, thresholds and parameters have one owner file each (table in
  [architecture](../../docs/development/architecture.md)); skills and docs link to it.
- Pushing, publishing, opening a PR, downloading, submitting or cancelling jobs, deleting results and
  remote actions need explicit permission.
  Private research data, credentials, environment dumps and private paths stay out of git and issues.

## Read next

| Situation | Read |
|---|---|
| Write or edit a rule (`modules/NAME/rules.smk`, `workflow/rules/*.smk`); any Snakemake syntax question | [snakemake-rule-conventions](references/snakemake-rule-conventions.md) |
| Which Snakemake feature does this already; what is deliberately not used | [snakemake-features](references/snakemake-features.md) |
| Which check proves what after a change; reuse, adoption, upgrade; records to update | [verification-toolbox](references/verification-toolbox.md) |
| Add a module, move code into a module directory, or add a template parameter | [adding-a-module](references/adding-a-module.md) |
| Write tests, run the suite, DAG dry-run tests, style ratchet | [testing](references/testing.md) |
| Split a slow step into chunks run on many nodes (new or old module) | [chunking](references/chunking.md) |
| Repair a user's failed run, build a patch release, contribute upstream | [repair-and-release](references/repair-and-release.md) |
| Fix a defect you found yourself (the failing test comes first) | [testing](references/testing.md#regression-tests-for-fixes) |
| Where does information belong | [architecture](../../docs/development/architecture.md) |
| How far is each module verified | [evidence](../../docs/development/evidence.md) |
| Open risks and owner decisions; the open goal | [risks](../../docs/development/roadmap/risks.md), `docs/development/roadmap/goal-*.md` |
| Contribution and public report rules | [contributing](../../CONTRIBUTING.md) |

## Facts that are easy to get wrong

- Rule files with a declared `rule_order` load first. The rank lives in `module.yaml` or in an
  additional rule file's `*.rules.yaml` sidecar. Unranked contributed modules follow in name order.
  The Snakefile sets `shell.prefix` (strict bash, thread caps, `TMPDIR`, release and snapshot checks).
- `CTX` (from `workflow/scripts/control/config.py`) is the only way to build paths and read settings.
- Control-plane errors (`workflow/scripts/control/*.py`, `scripts/pipeline.py`) need a registered
  code in `workflow/scripts/control/errors.py`; then regenerate `docs/usage/errors.md`.
- `docs/development/module-map.md`, `docs/usage/errors.md`, `docs/usage/status-schema.md` and
  `tests/fingerprints/` are generated. Never edit them by hand. A new or renamed test file changes the
  module map too: run `python scripts/module_map.py`.
- Register module-specific errors under `errors:` in their `module.yaml`; `python scripts/generate_error_docs.py`
  regenerates `docs/usage/errors.md`.

## Report precisely

Name the files changed, the tests run and their counts, method/interface changes (listed
separately from refactoring), and the [verification level](../../docs/development/evidence.md#verification-levels)
reached. Update the module's evidence row when a real-tool run promotes it.
