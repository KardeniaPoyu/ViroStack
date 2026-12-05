# Monitoring a run

Read this when: the user asks how a run is going, whether it is finished or stuck, wants
progress updates, or you are about to check on a run that was started earlier.

You need:
- The run directory `RUN` (the `run.directory` of the configuration, for example
  `/data/study-a/runs/run-001`).
- A shell on the machine where `RUN` lives (wherever `RUN` and `sacct` are visible).
- No permission: monitoring only reads. Anything that changes the run needs the user's go-ahead.

## The one command

Check a run with exactly this command, every time:

```bash
python scripts/pipeline.py status --run RUN --json
```

It reads Snakemake's own log, the writer guard, the attempt records and, on Slurm, `sacct`
(read-only) and combines them. Nothing else gives the same answer, so do not replace it with
`squeue`, `ls`, `tail` or counting files. The fields are documented in
[status-schema](../../../docs/usage/status-schema.md). First check `schema`: it must be
`virostack.status/1`. If it is different, stop and tell the user that this guide and the
checkout disagree.

For a progress update in chat, the same report as one line:

```bash
python scripts/pipeline.py status --run RUN --brief
```

Exit code 2 (`IDN001`) means `RUN` is not a run directory: use `run.directory` from `CONFIG`.

## How often

| Situation | Check |
|---|---|
| Within the first hour after `run` or `resume` | Every 10 to 15 minutes |
| A long run, nothing wrong so far | Every 1 to 2 hours, or when the user asks |
| `phase` is `failing`, `failed`, `interrupted` or `unknown` | Stop polling; report now |

Never check more often than every 5 minutes. Do not run `--watch` yourself: it blocks until the
run ends. Suggest it to a person at a terminal:
`python scripts/pipeline.py status --run RUN --watch --interval 60`.

## Read the JSON in this order

1. `schema`: `virostack.status/1`.
2. `phase`: see the table below.
3. `next.command`, `next.why`: the one next step. `next.read_only` false: it computes, so ask first, do not run it.
4. `suggestions[]`: optional extra steps beside `next` (see [Suggestions](#suggestions)).
5. `progress`: `done`, `total`, `percent`. If `progress.source` is `none`, say "progress unknown";
   do not guess. Counts cover the jobs of the latest attempt only (after `resume`, what was left).
6. `running_jobs.count`.
7. `failed_jobs[]`: `rule`, `wildcards`, `exit_class`, `exit_evidence`, `hint`, `log_tails`.
8. `timing.elapsed_seconds` and `timing.eta_seconds`. The ETA is a linear estimate: always call
   it an estimate. Never compute your own.

| `phase` | Meaning | What you do |
|---|---|---|
| `not_started` | No attempt yet | Tell the user; starting it needs their go-ahead |
| `running` | Controller alive, no failed job | Post the brief line; check again later |
| `failing` | Controller alive, a job already failed | Post the failure report below; ask whether to let it finish or stop it ([failures-and-recovery](failures-and-recovery.md)) |
| `failed` | Latest attempt failed | Post the failure report; then [failures-and-recovery](failures-and-recovery.md) |
| `interrupted` | Controller stopped without finishing | Post the failure report; `resume` only with the user's go-ahead |
| `succeeded` | Latest attempt finished | Post the brief line; results are in `RUN/results` |
| `unknown` | Status cannot decide from here | Post the brief line and `next.why`; ask the user |

## What to post to the user

For `running`, `succeeded` and `not_started`: the `brief` field (or the `--brief` output),
unchanged, as one line in a text block, then any suggestions as questions (see
[Suggestions](#suggestions)). Nothing else is needed.

For `failing`, `failed`, `interrupted` and `unknown`: the brief line, then one line per failed
job, then `Why:` with `next.why`:

```text
run-001: failing | 41/120 steps (34.2%) | running 3 | failed 1: assemble s=s2 (oom) | elapsed 2h14m | eta ~4h18m | NEXT: inspect_failures
- assemble s=s2: oom (std::bad_alloc); log: logs/assemble/s2.log
Why: attempt ... is still running but 1 job(s) already failed ...
```

The job line is `- RULE WILDCARDS: EXIT_CLASS (EXIT_EVIDENCE); log: FIRST LOG PATH`, filled
from `failed_jobs[]`. Quote at most the `log_tails` lines of that job if the user asks for more.
Do not reformat the brief line, add your own tables, or paste other log excerpts.

`exit_class` tells the usual remedy (`hint` has the exact wording): `oom` and `timeout` need
more `mem_mb` or `runtime` for that rule in the profile, then `resume`; `disk` needs free space;
`node_failure` is transient; `cancelled` and `unknown` go to the user; `tool_error` means
reading that failed job's tool log, starting with its `log_tails`
([failures-and-recovery](failures-and-recovery.md) step 4). This is diagnosis of one failed job,
not a way to check the run's state.

## Suggestions

`status` may add up to two optional steps: `suggestions[]` in the JSON (`rule`, `command`, `why`,
`read_only`), `SUGGEST:` lines after `NEXT:` in the text report. They are offered only beside a
`next` that does not say wait, stop or ask, and they never replace it. The rules are listed in
[status-schema](../../../docs/usage/status-schema.md#suggestions).

- After the brief line (and `Why:`), relay each one to the user as a question, one per line, with
  its `why`: "Do you want me to ...? (WHY)". Do not drop one and do not add your own.
- `read_only` true and the command starts with `python scripts/pipeline.py`: you may run it
  directly, once its capitalised placeholders (`NEW.yaml`, `NEW_RUN`, `DIR`, `CONFIG`) are filled
  with values the user gave or confirmed. Show the output.
- `read_only` false, or any other command: ask first and wait for a clear yes. This includes
  `methods` (writes files) and a `resume` started from the frozen release.
- Never run a Snakemake command against the run directory because of a suggestion.

```text
NEXT: python scripts/pipeline.py resume --config CONFIG --profile PROFILE
SUGGEST: python /releases/ab12.../scripts/pipeline.py resume --config CONFIG --profile PROFILE  # not read-only, ask the user first; this checkout's workflow code differs ...
```

## When the user wants help with a problem

Create the standard support bundle instead of collecting logs yourself:

```bash
python scripts/pipeline.py diagnose --run RUN
```

It writes `PROJECT/support/case-<time>/` with always the same five files: `summary.md` (fixed
headings: Run, Brief, Next step, Failed jobs, Progress, Release and environment, Configuration
differences from defaults, Files, Not included, Repair notes), `status.json`,
`snakemake-log-tail.txt`, `environment.json` and `config-diff.json`. Give the user the path of
`summary.md`. It holds no reads, environment variables, credentials, sample tables or input
paths, and credential-like lines are redacted, but the user reviews it before sharing it
anywhere. Never upload it yourself. Add `--project DIR` only if `diagnose` asks for it.

## Never

- Never judge a run from `squeue` or `sacct` alone. An empty queue does not mean finished: the
  controller may be between submissions, or jobs may have failed. `status` already asks Slurm.
- Never tail, grep or open logs to decide the state of a run (running, stuck, finished, how far
  along): `RUN/.snakemake/log/`, `RUN/logs/`, Slurm logs and the controller log do not tell you
  that; `status` does. Diagnosing why one job already failed is different: read that job's
  `failed_jobs[].log_tails` first and, if they are not enough, the log files they point to
  ([failures-and-recovery](failures-and-recovery.md) step 4).
- Never count result files or compare timestamps to estimate progress.
- Never delete or touch `RUN/.writer`, `RUN/.snakemake/locks/` or `RUN/.snakemake/incomplete/`,
  and never run `snakemake --unlock`.
- Never start, resume, cancel (`scancel`) or restart anything to "speed things up". Each needs
  the user's explicit go-ahead.
- Never run `status` in a tight loop or leave `--watch` running in your own session.

## When the run has succeeded

Before the user reads results, run the two read-only checks (result invariants; the four result
contracts) and show them every `FAIL`, `SKIP` and `not applicable` line as printed:

```bash
python scripts/acceptance.py --run RUN --output REPORT.md
python scripts/verify_contracts.py --run RUN
```

Put `REPORT.md` outside `RUN`. Exit code 1 means at least one check failed: report it, do not edit
result files. The "Evidence draft" is for the maintainer, not a verification record ([acceptance](../../../docs/usage/results.md#acceptance-check-of-a-finished-run), [contracts](../../../docs/usage/results.md#contract-check-of-a-finished-run)).
