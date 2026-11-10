# Failures and recovery

Read this when: a run failed, was killed, seems stuck, prints an `ERROR [CODE]`, or the user
asks "what happened to my run?" or "can I continue?".

You need:
- The run directory `RUN` (the `run.directory` of the configuration, for example
  `/data/study-a/runs/run-001`) and, if known, the editable configuration `CONFIG`.
- Access to the machine where the run lives. For Slurm, also `squeue`/`sacct`.
- The user's permission before resuming, starting a new run, cancelling jobs or clearing a guard.

Background: [recovery](../../../docs/usage/recovery.md) (decision table, guard, `extend`) and
[error codes](../../../docs/usage/errors.md).

## Steps

1. Always start with the read-only status report. It never changes anything:

   ```bash
   python scripts/pipeline.py status --run RUN --config CONFIG --json
   ```

   Leave out `--config CONFIG` only if you do not know it; then edits cannot be detected.
   Exit code 0 means a report was produced. Exit code 2 means `RUN` is not a run directory
   (`IDN001`): use the `run.directory` value from `CONFIG`.

2. Read these JSON fields, in this order:

   | Field | What it tells you |
   |---|---|
   | `phase` | `not_started`, `running`, `failing`, `stale_guard`, `guard_other_host`, `guard_unreadable`, `failed`, `succeeded` or `unknown` |
   | `controller` | Present after `run --detach`: pid, host and the controller log to `tail -f` |
   | `guard` | Is a controller still writing? `liveness` is `alive`, `dead` (stale), `unknown_other_host` or `unreadable` |
   | `attempts.latest` | The last attempt and whether it `succeeded` or `failed` |
   | `failed_jobs` | Failed rule names, wildcards (often the sample), declared log files and their last lines |
   | `config_drift` | `changed: true` means `CONFIG` differs from what the run used |
   | `identity.release` | Whether the frozen code release still verifies |
   | `next` | The safe next command (`next.command`) and why (`next.why`) |

3. Follow `next.command`. The rules behind it (first match wins):

   | Situation | What to do |
   |---|---|
   | Guard held and the controller is alive | Wait. Never start a second run on the same directory |
   | Phase `failing`: controller alive but a job already failed | Read `failed_jobs` now; letting it finish (keep-going) or stopping it yourself is the user's call. Then fix and `resume` |
   | Guard held, same host, controller dead | `python scripts/pipeline.py resume --config CONFIG` (records the interruption, then continues) |
   | Guard held on another host | Check that host (`ps -p PID`, or `squeue -j JOBID`); run `resume` there |
   | Guard owner unreadable | Inspect by hand and ask the user; nothing is automatic |
   | Release missing or does not verify | New run with a new `run.directory`; do not resume |
   | `CONFIG` changed since the run | New run with a new `run.directory` |
   | Failed or interrupted, nothing changed | `python scripts/pipeline.py resume --config CONFIG` |
   | Succeeded | Results in `RUN/results`, report in `RUN/report/index.html` |

4. Before resuming, understand the failure. Open the log files named in `failed_jobs`.
   Classify the cause:

   | Cause | Signs | Action |
   |---|---|---|
   | Out of memory / time limit | Slurm state `OUT_OF_MEMORY` or `TIMEOUT` (`sacct -j JOBID --format=JobID,State,ExitCode,Elapsed,MaxRSS`), or the tool log says killed | Raise that rule's `mem_mb` or `runtime` in the profile's `set-resources`, then `resume` |
   | Transient (node failure, network, full disk now fixed) | Error unrelated to the data | `resume` |
   | Wrong input, path or setting | Tool reports bad input or missing file | Fix `CONFIG`/inputs, then a NEW run (new `run.directory`) |
   | Database problem | `RES00x` codes | [databases](databases.md); then usually a new run |
   | Code defect | Python traceback in a workflow script | Create a support case (step 6) and hand over to virome-maintain |

5. "Resume", "new run" and "extend" are different:
   - `resume` continues the SAME run. Only for transient failures or a memory/runtime change.
     Snakemake reruns incomplete jobs and skips finished ones.
   - A new run is a new `run.directory` in `CONFIG` (or a copy of `CONFIG`), then
     `python scripts/pipeline.py run --config CONFIG`. Use it whenever science changed.
   - `extend` adds a module on top of a finished run. Read [adding-analyses](adding-analyses.md).

6. For a code defect or anything you cannot explain, create a private support case:

   ```bash
   python scripts/pipeline.py diagnose --project /data/study-a --run RUN --case case-001
   ```

   It writes `/data/study-a/support/case-001/` with diagnostics and bounded log tails. Review it
   before sharing anything. Then route to [virome-maintain](../../virome-maintain/SKILL.md).

## Input and disk preflight

`INT001`-`INT004` (corrupt gzip, unequal R1/R2 counts, unpaired read names, md5 mismatch) and `DSK001` (low disk) come from `check`/`run`/`resume` before any compute. Fix the file or free space as the NEXT line says. Results are cached under `PROJECT/.workflow/intake` and `.workflow/hashes`; `VIROME_FORCE_REHASH=1` re-reads everything ([preflight checks](../../../docs/usage/running.md#preflight-checks-and-caches)).

## If you see

- `IDN002`: the effective configuration or identity changed since the run began (an upgrade
  that changed a module default counts). Do not resume. Set a new `run.directory`, or reuse the
  finished products with `extend --from-run`. If only new modules were enabled on a finished run,
  use `add` ([adding-analyses](adding-analyses.md)).
- `IDN003`: the run directory holds files the workflow did not create. Choose a new empty
  `run.directory`; do not delete the old one.
- `IDN004`: a writer guard is held. Go to step 1. Never delete `.writer` by hand.
- `IDN007`: attempt record conflict. Do not retry or delete anything. Ask the user.
- `IDN008`: the Conda environment differs from the one the run used. Do not resume. Restore the
  environment, or start a new run with `--conda-prefix NEW_DIR`.
- `RUN003`: nothing to resume. Use `run` for a new run directory.
- Snakemake says the directory "cannot be locked": read
  [snakemake-for-users](snakemake-for-users.md#locks-two-different-things) before doing anything.
- Any other code: look it up in [error codes](../../../docs/usage/errors.md) and do what `NEXT:` says.

Keep results, `.snakemake/`, `.writer` and `provenance/`: they are how `status` and `resume` know
what happened. Changed parameters mean a new run, not `resume`. Cancel jobs only with the user's
go-ahead.
