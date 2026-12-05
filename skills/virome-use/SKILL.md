---
name: virome-use
description: Configure, prepare, run, resume, diagnose and inspect this ViroStack repository for one or more research projects, locally or on Slurm. Use its matching repository version; code changes belong to virome-maintain.
---

# Use ViroStack

This skill helps a user run the virome workflow on their own data. It covers creating a project,
setting up databases, previewing, running locally or on Slurm, and recovering from failures.
Changing code, rules or methods belongs to [virome-maintain](../virome-maintain/SKILL.md).

Use the copy of this file in the checkout you will run, and resolve links from there. Without a
terminal or SSH access, give the user the exact commands and say you did not run them.

## How to work

1. Find four things first: the workflow checkout, the project directory, the configuration file
   (`PROJECT/configs/NAME/config.yaml`) and what the user wants done. On an existing project,
   start with [tracking-a-project](references/tracking-a-project.md).
2. Open the one reference from the table below that matches the situation. Read it fully.
   Read another reference only when the first one tells you to.
3. Run commands from the workflow checkout as `python scripts/pipeline.py SUBCOMMAND ...`.
   `python scripts/pipeline.py SUBCOMMAND --help` is authoritative for flags.
4. Every error from `pipeline.py` prints `ERROR [CODE]`, a `NEXT:` line and a `DOCS:` link.
   Do what `NEXT:` says. If `NEXT:` says "ask the user", stop and ask. `status`, `check` and `plan` may
   add up to two `SUGGEST:` lines: relay each to the user as a question; run one yourself only if it is
   marked read-only.

## Rules that protect results

- Outputs, `status.json` files and markers come from running the tools. A placeholder or touched
  file hides a failure from everyone who reads the results later; find the cause instead.
- Run state (`.snakemake/`, `.writer`, `provenance/`, `results/`) is the record of what happened.
  Keep it; `status` and `resume` rely on it. Release files used by a running job stay unchanged.
- Native Snakemake flags go after `--` on `plan`/`run`/`resume`/`add`; the few that would rewrite
  recorded results are refused with an alternative ([snakemake-native](references/snakemake-native.md)).
- Samples, database versions and paths come from the user. If one is unknown, ask.
- Per-project changes go in the project's configuration, not in `config/` of the checkout.
- Downloads, building environments, job submission, cancelling, deleting, sending data and publishing need the user's go-ahead.

## Read next

| Situation | Read |
|---|---|
| Starting from nothing: SSH key and alias, site card, `doctor`, then environments, databases, data | [getting-started](references/getting-started.md) |
| New user, first project, run on one Linux machine | [first-run-local](references/first-run-local.md) |
| Install the controller and tool environments, share them in a lab, slow Conda downloads | [environments](references/environments.md) |
| Sequencing data delivered (Baidu Netdisk, links, FTP); upload, resume, verify checksums | [transferring-data](references/transferring-data.md) |
| Turn a delivery into `samples.tsv`: lanes, top-ups, names that differ from the provider's sheet | [intake](references/intake.md) |
| Choose modules, fill samples, use existing assemblies or a catalog, continue another workflow's run, old configuration | [configuring](references/configuring.md) |
| `check` lists missing databases, or the user asks how to get a database | [databases](references/databases.md) |
| First database install, an install that failed or looks wrong, slow database downloads | [database-install-guide](references/database-install-guide.md) |
| Run on Slurm/HPC, edit a profile, memory/runtime/threads, keep the controller alive | [slurm-and-profiles](references/slurm-and-profiles.md), idle cores: [cores-and-threads](references/cores-and-threads.md) |
| Few jobs allowed per user, thousands of short jobs: one allocation, job groups, job arrays | [fewer-submissions](references/fewer-submissions.md) |
| "How is my run going?", progress updates, is it finished, a problem report for help | [monitoring](references/monitoring.md) |
| Starting a session on an existing project; before or after changing a run | [tracking-a-project](references/tracking-a-project.md) |
| Before proposing any pilot, trial or full run (size it with [estimating-work](references/estimating-work.md)); wall-time limit, check results between phases, submit in pieces | [staged-runs](references/staged-runs.md) |
| A Snakemake feature: partial runs, retries, "why would it rerun", locks, any flag | [snakemake-native](references/snakemake-native.md) |
| A run failed, stopped, hangs, or its state is unclear | [failures-and-recovery](references/failures-and-recovery.md) |
| Add a module to a finished run (annotation, diversity, ...) | [adding-analyses](references/adding-analyses.md) |
| Explain a plan, a Snakemake error block, or the two kinds of lock | [snakemake-for-users](references/snakemake-for-users.md) |
| "Where is my X file?" / what a result means | [outputs](../../docs/usage/outputs.md), then [results](../../docs/usage/results.md) |
| Columns, units, denominators, joins; a methods section, software versions, citations | [data dictionary](../../docs/usage/data-dictionary.md); `pipeline.py methods --run RUN` (writes files) |
| Writing up results: what the products support, suggested wording, a submission package | `pipeline.py audit --run RUN` (read-only checks; `export` and `crate` write files; claim ids in `config/claims/`), `pipeline.py claims --text DRAFT`, then `pipeline.py export --run RUN` (and `crate --run RUN`) |
| Does a result hold if one threshold changes? | `pipeline.py sensitivity --config CONFIG --set MODULE.KEY=VALUE --run DIR`, reuse with `extend --from-run`, then `pipeline.py compare --run A --run B --output DIR`; ask before starting runs |

## Facts that are easy to get wrong

- `check` and `plan` only inspect. `prepare --execute` creates Conda environments. `run` and
  `resume` compute and, with a Slurm profile, submit jobs.
- Before a project's first Slurm submission, read `site.yaml` `slurm.run_mode`. If it is missing or
  `REPLACE`, ask the user the site facts and the mode
  ([run-modes](references/run-modes.md)); never
  choose the mode or assume a site rule for them.
- "Restart it", "get it going again" or "continue" is a request, not yet the go-ahead to compute.
  First run `status --run RUN --config CONFIG`, tell the user what it shows (phase, failed jobs,
  whether the configuration changed), then offer its NEXT command exactly as printed (it keeps the
  run's `--profile`) as a question and wait. If `config_drift.changed`, say what differs instead.
- `plan` always previews in a temporary directory, so it shows the full computation for the
  configuration, not only the jobs still missing in an existing run.
- A disabled module must stay disabled. If a later module needs its product, supply an existing
  file in the configuration or ask the user to enable the producer.
- Changing science (parameters, inputs, databases, code) means a new run with a new
  `run.directory`. Only a transient failure with nothing changed uses `resume`.

## Report precisely

Say which configuration and run you used, which commands you ran (and which you only proposed),
what passed, and where outputs and logs are. Missing results, no hits,
filtered candidates, modules that did not run and failed jobs are different states.
