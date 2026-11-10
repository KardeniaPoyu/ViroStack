---
name: virome-use
description: Configure, prepare, run, resume, diagnose and inspect this Virome Workflow repository for one or more research projects, locally or on Slurm. Use its matching repository version; code changes belong to virome-maintain.
---

# Use Virome Workflow

This skill helps a user run the virome workflow on their own data. It covers creating a project,
setting up databases, previewing, running locally or on Slurm, and recovering from failures.
Changing code, rules or methods belongs to [virome-maintain](../virome-maintain/SKILL.md).

Use the copy of this file that lives in the checkout you will run. Resolve every link below from
that checkout. Do not assume you have a terminal or SSH access: if you cannot run a command, give
the user the exact command and say that you did not run it.

## How to work

1. Find four things first: the workflow checkout, the project directory, the configuration file
   (`PROJECT/configs/NAME/config.yaml`) and what the user wants done.
2. Open the one reference from the table below that matches the situation. Read it fully.
   Read another reference only when the first one tells you to.
3. Run commands from the workflow checkout as `python scripts/pipeline.py SUBCOMMAND ...`.
   If you are unsure about a flag, run `python scripts/pipeline.py SUBCOMMAND --help`. Never guess.
4. Every error from `pipeline.py` prints `ERROR [CODE]`, a `NEXT:` line and a `DOCS:` link.
   Do what `NEXT:` says. If `NEXT:` says "ask the user", stop and ask.

## Hard rules

Never do these, even if it looks like it would fix the problem:

- Never edit, move or delete files of a release that an active or queued run uses.
- Never create, touch, copy or fake an output file, `status.json`, PASS marker or `.done` file.
- Never delete `.snakemake/`, `.writer`, `provenance/`, `results/` or a run directory to "fix" a run.
- Never call `snakemake` directly instead of `pipeline.py`, unless a reference tells you to.
- Never use `--touch`, `--forceall`, `--forcerun`, `--unlock`, `--nolock` or
  `--delete-all-output` as a repair. See [snakemake-for-users](references/snakemake-for-users.md).
- Never invent a flag, a database version, a sample or a placeholder path.
- Never edit `config/modules/*.yaml` or `config/defaults_contract.json` in the checkout for one
  project. Edit the project's own configuration file.
- Never download, submit jobs, cancel jobs, delete data or publish anything without the user's
  permission. Permission to inspect is not permission to change.

## Read next

| Situation | Read |
|---|---|
| New user, first project, run on one Linux machine | [first-run-local](references/first-run-local.md) |
| Choose modules, fill samples, use existing assemblies or a catalog, old configuration | [configuring](references/configuring.md) |
| `check` lists missing databases, or the user asks how to get a database | [databases](references/databases.md) |
| Run on Slurm/HPC, edit a profile, memory/runtime/threads, keep the controller alive | [slurm-and-profiles](references/slurm-and-profiles.md) |
| A run failed, stopped, hangs, or its state is unclear | [failures-and-recovery](references/failures-and-recovery.md) |
| Add a module to a finished run (annotation, diversity, ...) | [adding-analyses](references/adding-analyses.md) |
| Explain a plan, a Snakemake error block, locks, or "why not just use snakemake flag X" | [snakemake-for-users](references/snakemake-for-users.md) |
| "Where is my X file?" / what a result means | [outputs](../../docs/usage/outputs.md), then [results](../../docs/usage/results.md) |

## Facts that are easy to get wrong

- `check` and `plan` only inspect. `prepare --execute` creates Conda environments. `run` and
  `resume` compute and, with a Slurm profile, submit jobs.
- `plan` always previews in a temporary directory, so it shows the full computation for the
  configuration, not only the jobs still missing in an existing run.
- A disabled module must stay disabled. If a later module needs its product, supply an existing
  file in the configuration or ask the user to enable the producer.
- Changing science (parameters, inputs, databases, code) means a new run with a new
  `run.directory`. Only a transient failure with nothing changed uses `resume`.
- A successful dry-run or a valid configuration is not a finished analysis.

## Report precisely

Say which configuration and run you used, which commands you ran (and which you only proposed),
what passed, where outputs and logs are, and what is still unverified. Missing results, no hits,
filtered candidates, modules that did not run and failed jobs are different states.
