---
name: virome-use
description: Configure, prepare, run, resume, diagnose and inspect this Virome Workflow repository for one or more research projects, locally or on Slurm. Use its matching repository version; code changes belong to virome-maintain.
---

# Use Virome Workflow

Identify the repository checkout/version, user project, configuration entrypoint and requested action. An installed copy of this skill must first locate the corresponding repository and read **that version's** skill. Resolve the links below from the repository, not an unrelated skill installation directory. Do not assume automatic skill discovery or that the agent has SSH/terminal access.

## Goal to recipe

| User goal | Start with |
|---|---|
| Paired reads to vOTU catalog and abundance | `python scripts/pipeline.py init --project DIR --recipe reads-to-votu-abundance`, then follow `DIR/NEXT-STEPS.md` |
| Same, without DeepVirFinder | The recipe, then set `deepvirfinder: false` in the generated config (comment marks the line); delete `dvf_models` from `databases.yaml` |
| Host reads present | The recipe, then enable `host_filter` with a host FASTA (see the comment in the config) |
| Existing assemblies, viral FASTA or catalog | Plain `init --project DIR`, or the recipe with upstream modules turned off; supply `contigs`, `viral_candidates` or `inputs.viral_catalog` instead |
| Add a module to finished work (annotation on an existing catalog, diversity on existing abundance) | `python scripts/pipeline.py extend --from-run OLD_RUN --config NEW_IN --output NEW_OUT --run NEW_RUN --dry-run` first; then without `--dry-run`, and follow its `NEXT` (check, plan, run). See [recovery](../../docs/usage/recovery.md#adding-a-module-to-finished-work-extend) |
| Failed or stuck run | `python scripts/pipeline.py status --run RUN --json` first, then [recovery](../../docs/usage/recovery.md) |
| "Where is my X file?" | [outputs guide](../../docs/usage/outputs.md) |

A recipe is only a generated, editable project config. Edit that file; never edit `config/modules/*.yaml` for one project. Recipes live in `config/recipes/`; `init --recipe` with an unknown name lists them.

## Read only the task's context

| Task | Read |
|---|---|
| Create/change configuration | [configuration](../../config/README.md), then the selected module files |
| Multiple studies or alternative analyses | [projects](../../docs/usage/projects.md) |
| Prepare environment/database | [environment specs](../../workflow/envs/README.md), [databases](../../docs/usage/databases.md), then the selected registry entry and its [acquisition guidance](../../docs/usage/resource-acquisition.md) |
| Execute locally/on HPC | [running](../../docs/usage/running.md), chosen profile |
| Resume or investigate failure | [recovery](../../docs/usage/recovery.md), run identity and relevant log excerpt |
| Find/interpret products | [outputs](../../docs/usage/outputs.md) (which file), [results](../../docs/usage/results.md) (how to read it), selected module description |

Do not load every module, historical document, source script or unrelated run. Explain unusual settings near their actual configuration owner; do not invent an extra project manual for routine edits.

## Configure and check

Use the version's command help, not remembered flags. Available helper actions are `init` (optionally `--recipe NAME`), `check`, `plan`, `migrate`, `extend`, `snapshot`, `prepare`, `run`, `resume`, `release`, `status`, `release-guard`, `diagnose` under `python scripts/pipeline.py`.

For a new project, use `init --project DIR`, select the intended modules and fill its sample table when those modules need samples. For a global-input-only analysis, use `samples: null` or an empty table; never invent a placeholder sample. For an existing project, inspect and edit only its chosen configuration. A disabled module must remain disabled; if a downstream task lacks an input, provide an explicit existing product or explain which producer needs to be enabled.

Schema 1 configurations must explicitly declare `defaults_contract: 2` for the supported default contract. A historical configuration lacking that declaration cannot safely inherit current defaults: recover the effective values from its original release or verify them manually. For a configuration already bound to the currently supported contract, `python scripts/pipeline.py migrate --config OLD --output NEW --run NEW_RUN` materializes effective settings into a new file and distinct run, alongside `NEW.diff`; it does not overwrite the old file or automatically convert unknown historical contracts. Resolve a relative `NEW_RUN` against `project.root`.

Run `check --config FILE`, then `plan --config FILE`. Report the selected modules, missing resources and actual planned computation. Configuration validity and dry-run success do not establish completed science. Do not create fake files, PASS markers or output directories to satisfy missing dependencies.

## Prepare and execute

**Databases step.** Run `check --config FILE` first: for every database the project still needs it prints a block with what the resource is, its access type (automatic recipe, tool setup or manual), the exact `manage.py` commands with your paths filled in and the doc anchor (the JSON on stdout carries the same list as `database_guidance`). Run those commands, not hand-edited YAML: `build` (automatic recipes such as CheckV), `tool-setup` (VirSorter2; add `--dry-run` first, Linux x86_64 and conda needed) and `register` (existing data) all accept `--write-config DATABASES_YAML`, which fills the entry's path, version and receipt, refuses to repoint an entry unless `--replace`, and keeps a `.bak` of anything it rewrites. `register --version LABEL` names the release for `user-supplied` entries ([version labels](../../docs/usage/resource-acquisition.md#version-labels-for-user-supplied-resources)). Then rerun `check`. Downloads, setup runs and licence/sign-in steps need the user's approval; see [databases](../../docs/usage/databases.md).

`prepare --config FILE` inspects requirements. Adding `--execute` creates selected Conda environments. For each needed database, inspect the manager’s `list`/`plan`, the selected registry entry and locate its resource ID in the acquisition guide. Read only the resources required by the selected modules. Prefer validating and registering an existing compatible resource; if absent, identify the supported acquisition, access conditions, version, disk and compute needs before proceeding. Database download, indexing and registration use the separate documented manager/DAG and can be expensive. Sign-in or license/terms acceptance requiring user action stays with the user. Follow the user's existing authorization, resource budget and cluster policy; do not repeat permission questions for authorized steps or infer authorization for extra computation.

`snapshot --config FILE` freezes a configuration for an explicitly managed native execution; the helper creates its own snapshot for execution. Before remote actions identify which machine holds code, data, configurations and run output. A local edit is not proof that the corresponding remote file changed. Fixed releases must include every actual helper script; never overwrite the code directory used by running or queued jobs.

Use `run --config FILE [--profile PATH]` for authorized new execution; the Slurm profile submits jobs. Use `plan` when only a preview is intended. Check terminal job state, required artifacts and declared content checks before reporting completion. Poll an authorized task in the current operation rather than inventing a separate monitoring service.

## Diagnose or recover

Every control-plane error prints `ERROR [CODE]`, a `NEXT:` line and a `DOCS:` anchor; follow `NEXT:` and consult [error codes](../../docs/usage/errors.md) rather than guessing. Where `NEXT:` says "ask the user", stop and ask.

When anything fails or a run's state is unclear, first run `python scripts/pipeline.py status --run RUN --json` (add `--config FILE` to detect edits). It is read-only and ends with a `next` command chosen by the decision table in [recovery](../../docs/usage/recovery.md); follow it rather than guessing. A stale guard is cleared only by `release-guard --run RUN --confirm-stale`, never by deleting `.writer`.

Read the failed run's recorded configuration, code identity and attempts. Check active writers/job state before considering recovery. `diagnose --project DIR --run DIR --case CASE` creates a private support case with paths/status, not a public upload.

Adding a module to finished work is not a resume: use `extend --from-run`, which reuses only completed products that verify against the source run's receipt, refuses a source with a writer guard, and reports every product it did not reuse and why. Never bind an old run's files by hand into `inputs` to skip identity checks.

Same-identity transient failures can use `resume --config FILE`. Scientific parameters, input content, databases, models or code changes require a new run. Mere path relocation requires identity verification. Do not use `--forceall`, `--touch`, `--unlock`, lock deletion or environment upgrades as generic repair shortcuts.

If a remote patch is needed, record the remote checkout and fixed-release destination, and route to [virome-maintain](../virome-maintain/SKILL.md), retaining the private case and original evidence. Do not cancel unrelated jobs, publish diagnostics or change methods under a configuration-only request.

## Report precisely

State what was edited/executed, which configuration and run were used, what checks passed, where outputs/logs are located and what remains unverified. Missing results, no hits, filtered candidates, unexecuted modules and failed tasks are different states. If tools or machine access are unavailable, provide reviewable actions and describe the limitation; do not claim execution.
