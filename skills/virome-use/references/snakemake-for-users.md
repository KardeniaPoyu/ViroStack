# Snakemake for users of this workflow

Read this when: you must explain a `plan`, read a Snakemake error block, or deal with a lock.
For Snakemake flags and features, read [snakemake-native](snakemake-native.md) instead.

You need: nothing installed beyond the controller environment. This page explains; it does not
replace [failures-and-recovery](failures-and-recovery.md) for deciding what to do.

## Words

- Rule: a recipe that turns input files into output files. Module rules live in `modules/NAME/`.
- Job: one use of a rule, for example rule `qc_reads` for sample `S1`.
- Wildcard: the variable part of a file name, for example `{sample}`.
- DAG: the graph of all jobs needed for the targets of the enabled modules.
- Run directory: `run.directory` of the configuration. Snakemake works inside it. Its
  `.snakemake/` folder holds Snakemake's own metadata, logs and locks.

## What pipeline.py adds around Snakemake

`pipeline.py` is a thin helper; Snakemake still schedules every job. Around it, `pipeline.py`:
checks the configuration and paths, freezes a code release and the configuration, verifies the
profile, always passes `--software-deployment-method conda`, `--rerun-incomplete` and
`--printshellcmds` to `run`/`resume`, and records each attempt and a writer guard. Extra Snakemake
flags go after `--` ([snakemake-native](snakemake-native.md)); calling `snakemake` directly on a
frozen release is described in [running](../../../docs/usage/running.md#native-snakemake).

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

## Native flags

Snakemake flags work after `--` on `plan`, `run`, `resume` and `add`. What each one is for, and the
few that are refused with an alternative: [snakemake-native](snakemake-native.md).

## Locks: two different things

| | Snakemake lock | Writer guard |
|---|---|---|
| Where | `RUN/.snakemake/locks/` | `RUN/.writer/owner.json` |
| Made by | Snakemake, for every run | This workflow, at the start of each attempt |
| Records | Only which files are in use | Attempt ID, pid, host, Slurm job ID, start time |
| Check it | (no safe check) | `python scripts/pipeline.py status --run RUN` |
| Clear it | Not part of the normal procedure | `resume` clears it itself, only when status says stale (same host, dead pid) |

A killed controller can leave both behind. Order of work:

1. Run `status`. If the guard is alive, wait. If it is stale, `resume` records the interruption and clears it.
   If it is on another host, check that host first.
2. Then `resume` (if nothing changed). If Snakemake still reports that the directory cannot be
   locked, tell the user and, with their go-ahead, run `resume --config CONFIG --unlock`. It
   removes Snakemake's lock only after the writer guard is gone and no Slurm job of the old
   attempt is active.

## Useful read-only facts

- Snakemake's own logs: `RUN/.snakemake/log/`. Tool logs: `RUN/logs/MODULE/...`.
- Slurm scheduler logs for `slurm-generic`: `RUN/logs/scheduler/`.
