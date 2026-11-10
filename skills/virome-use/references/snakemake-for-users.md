# Snakemake for users of this workflow

Read this when: you must explain a `plan`, read a Snakemake error block, deal with a lock, or
someone suggests a Snakemake flag such as `--touch`, `--unlock` or `--forceall`.

You need: nothing installed beyond the controller environment. This page explains; it does not
replace [failures-and-recovery](failures-and-recovery.md) for deciding what to do.

## Words

- Rule: a recipe in `workflow/rules/*.smk` that turns input files into output files.
- Job: one use of a rule, for example rule `qc_reads` for sample `S1`.
- Wildcard: the variable part of a file name, for example `{sample}`.
- DAG: the graph of all jobs needed for the targets of the enabled modules.
- Run directory: `run.directory` of the configuration. Snakemake works inside it. Its
  `.snakemake/` folder holds Snakemake's own metadata, logs and locks.

## What pipeline.py adds around Snakemake

`pipeline.py` is a thin helper; Snakemake still schedules every job. Around it, `pipeline.py`:
checks the configuration and paths, freezes a code release and the configuration, verifies the
profile, always passes `--software-deployment-method conda`, `--rerun-incomplete` and
`--printshellcmds` to `run`/`resume`, and records each attempt and a writer guard. Because of
these checks, calling `snakemake` yourself skips protection. Native Snakemake is documented only
in [running](../../../docs/usage/running.md) for frozen releases; use it only if the user asks.

## Reading a plan

`plan` runs `snakemake --dry-run` in a temporary directory. It therefore always shows the full
computation for the configuration, not the jobs still missing in an existing run.

1. `Job stats:` table: one line per rule with its job count, and a `total`. Check that every
   enabled module has rules and that no disabled module appears.
2. One block per job: `rule NAME:`, `input:`, `output:`, `log:`, `wildcards:` (which sample),
   `resources:` (`mem_mb`, `runtime`), `reason:` (why it would run, for example
   `Missing output files`), then `Shell command:`.
3. Rule names in the plan are the names you use in a profile's `set-resources`.

## Reading a Snakemake error block

A failed job prints a block like this (shortened):

```text
Error in rule qc_reads:
    jobid: 2
    output: RUN/results/qc/S1/reads_1.fq.gz, ...
    log: RUN/logs/qc/S1/fastp.log (check log file(s) for error details)
    shell:
        python .../reads/process.py --task qc ...
        (command exited with non-zero exit code)
Exiting because a job execution failed. Look below for error messages
Complete log(s): RUN/.snakemake/log/DATE.snakemake.log
```

1. `Error in rule NAME` tells you which step failed. `wildcards:` (if shown) tells you the sample.
2. The real reason is almost never in this block. Open the file after `log:`. That is the tool's output.
3. With several failures, Snakemake repeats the blocks at the end. Treat each rule separately.
4. `status --run RUN --json` collects the same facts (`failed_jobs` with log tails). Prefer it.
5. Errors before `Building DAG of jobs...` finishes are configuration problems, not job failures.
   They come with `ERROR [CODE]` from `pipeline.py`; follow its `NEXT:` line.

## Flags you must not use here, and why

| Flag or action | What it does | Why not here |
|---|---|---|
| `--touch` | Marks outputs up to date without running anything | Fakes results; later steps read files that were never produced correctly |
| `--forceall`, `--forcerun` | Recomputes everything, or the named rules, in the same run | Changes products of a recorded run; a recompute belongs in a new run |
| `--unlock` | Removes Snakemake's lock | A live controller may still be writing; see locks below |
| `--nolock` | Runs without a lock | Two controllers could write the same run |
| `--delete-all-output` | Deletes all outputs | Destroys results and evidence |
| deleting `.snakemake/` | Loses Snakemake's records of incomplete jobs and code/params changes | Snakemake can no longer tell which outputs are broken |
| `--config` / `--configfile` overrides | Changes settings on the command line | Refused (`CFG004`); settings live only in `CONFIG` |

`--rerun-incomplete` is fine: `run` and `resume` already pass it, so jobs that were cut off are
redone instead of trusted.

## Locks: two different things

| | Snakemake lock | Writer guard |
|---|---|---|
| Where | `RUN/.snakemake/locks/` | `RUN/.writer/owner.json` |
| Made by | Snakemake, for every run | This workflow, at the start of each attempt |
| Records | Only which files are in use | Attempt ID, pid, host, Slurm job ID, start time |
| Check it | (no safe check) | `python scripts/pipeline.py status --run RUN` |
| Clear it | Not part of the normal procedure | `python scripts/pipeline.py release-guard --run RUN --confirm-stale`, only when status says stale |

A killed controller can leave both behind. Order of work:

1. Run `status`. If the guard is alive, wait. If it is stale, clear it with `release-guard`.
   If it is on another host, check that host first.
2. Then `resume` (if nothing changed). If Snakemake still reports that the directory cannot be
   locked, stop and ask the user. **Not documented in this repository:** a procedure for a
   leftover Snakemake lock. Running `snakemake --unlock` needs the user's explicit decision after
   you have confirmed that no controller for this run is alive on any host.

## Useful read-only facts

- Snakemake's own logs: `RUN/.snakemake/log/`. Tool logs: `RUN/logs/MODULE/...`.
- Slurm scheduler logs for `slurm-generic`: `RUN/logs/scheduler/`.
