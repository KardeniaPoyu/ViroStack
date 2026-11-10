---
name: virome-maintain
description: Maintain or repair this Virome Workflow repository, including configuration/output interfaces, tool or database adapters, regression tests, immutable HPC patch releases and upstream contributions. Use for implementation changes rather than routine project configuration.
---

# Maintain Virome Workflow

This skill is for changing the workflow itself: rules, scripts, module templates, control code,
tests, and patch releases. Running a user's project belongs to [virome-use](../virome-use/SKILL.md).

## How to work

1. Bind to the checkout you change. Run `git rev-parse --show-toplevel` and confirm it is this
   repository (a release without `.git` can resolve to a parent repository). Run `git status`
   and keep other people's uncommitted work.
2. Find the module in the [module map](../../docs/development/module-map.md). Read only the files
   listed for it: template, rules, scripts, environments, databases, tests.
3. Classify the change before editing:
   - Refactor: same computation, same identifiers, same outputs.
   - Defect fix: needs a reproducer and a stated expected behaviour.
   - Method or interface change: tool/database/model version, threshold, candidate merging,
     sequence IDs, field meaning, evidence state, config key or default. Report it separately.
4. Open the one reference from the table below. Follow its steps in order.
5. Run the tests ([testing](references/testing.md)) and report exactly what was verified.

## Hard rules

- Snakemake owns the DAG, scheduling and retries. Never add a second scheduler, a job loop,
  a polling service or dependency logic outside rule `input:`/`output:`.
- A disabled module must not execute through any entrypoint. Never define its rules or add its
  targets outside `if CTX.enabled('module'):`.
- No defaults in code. Defaults live only in `config/modules/NAME.yaml`; code reads
  `settings['key']`, never `settings.get('key', default)`.
- Never write fake outputs, success markers, receipts or placeholder files, and never relax a
  check so a broken result passes.
- Never edit a release used by an active or queued job. A code change means a new release and a new run.
- Never change `config/defaults_contract.json` or a historical hash without the contract
  procedure in [adding-a-module](references/adding-a-module.md).
- Never put tool versions, thresholds or other parameters into skills or new docs. Link to the
  owner file instead (see the table in [architecture](../../docs/development/architecture.md)).
- Never push, publish, open a PR, cancel jobs or touch remote systems without explicit permission.
- Never copy private research data, credentials, full environment dumps or private paths into
  the repository, an issue or a commit.

## Read next

| Situation | Read |
|---|---|
| Write or edit a rule in `workflow/rules/*.smk`; any Snakemake syntax question | [snakemake-rule-conventions](references/snakemake-rule-conventions.md) |
| Add a new module, or add a parameter to a module template | [adding-a-module](references/adding-a-module.md) |
| Write tests, run the suite, DAG dry-run tests, style ratchet | [testing](references/testing.md) |
| Repair a user's failed run, build a patch release, contribute upstream | [repair-and-release](references/repair-and-release.md) |
| Where does information belong | [architecture](../../docs/development/architecture.md) |
| How far is each module verified | [evidence](../../docs/development/evidence.md), [validation levels](../../docs/development/validation.md) |
| Contribution and public report rules | [contributing](../../CONTRIBUTING.md) |

## Facts that are easy to get wrong

- Module rule files are included by the list in `workflow/Snakefile`. The Snakefile, not your rule, sets
  `shell.prefix` (strict bash, thread caps, `TMPDIR`, release and snapshot checks).
- `CTX` (from `workflow/scripts/control/config.py`) is the only way to build paths and read settings.
- Control-plane errors (`workflow/scripts/control/*.py`, `scripts/pipeline.py`) need a registered
  code in `workflow/scripts/control/errors.py`; then regenerate `docs/usage/errors.md`.
- `docs/development/module-map.md` and `docs/usage/errors.md` are generated. Never edit them by hand.
- A passing synthetic test is not a real-tool run, and a real-tool run is not scientific acceptance.

## Report precisely

Name the files changed, the tests run and their counts, method/interface changes (listed
separately from refactoring), and what remains unverified (environment build, real tool, Slurm,
science). Use the [validation levels](../../docs/development/validation.md).
