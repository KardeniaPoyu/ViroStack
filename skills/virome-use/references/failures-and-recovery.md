# Failures and recovery

Read this when: a run failed, was killed, seems stuck, prints an `ERROR [CODE]`, or the user
asks "what happened to my run?" or "can I continue?".

You need:
- The run directory `RUN` (the `run.directory` of the configuration, for example
  `/data/study-a/runs/run-001`) and, if known, the editable configuration `CONFIG`.
- Access to the machine where the run lives. For Slurm, also `squeue`/`sacct`.
- The user's permission before resuming, starting a new run, cancelling jobs or clearing a guard.
  Being asked to "get it going again" is not that permission yet: report what `status` shows and
  offer the exact command as a question first.

Background: [recovery](../../../docs/usage/recovery.md) (decision table, guard, `extend`),
[error codes](../../../docs/usage/errors.md) and the [status schema](../../../docs/usage/status-schema.md).
To report progress or a failure to the user, use the fixed format in [monitoring](monitoring.md).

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
   | `schema` | Must be `virostack.status/1` |
   | `phase` | `not_started`, `running`, `failing`, `failed`, `interrupted`, `succeeded` or `unknown` |
   | `brief` | One line to post to the user ([monitoring](monitoring.md)) |
   | `controller` | Present after `run --detach`: pid, host and the controller log |
   | `guard` | Is a controller still writing? `liveness` is `alive`, `dead` (stale), `unknown_other_host` or `unreadable` |
   | `attempts.latest` | The last attempt and whether it `succeeded`, `failed` or was `interrupted` |
   | `failed_jobs` | Failed rule, wildcards (often the sample), log files with their last lines, Slurm job id and state, `exit_class` (`oom`, `timeout`, `disk`, `node_failure`, `cancelled`, `tool_error`, `unknown`) with `exit_evidence` and `hint` |
   | `config_drift` | `changed: true` means `CONFIG` differs from what the run used |
   | `identity.release` | Whether the frozen code release still verifies |
   | `next` | The safe next command (`next.command`), why (`next.why`) and the decision row (`next.rule`) |

3. Follow `next.command`. The rules behind it (first match wins; `next.rule` names the row):

   | Situation | What to do |
   |---|---|
   | Guard held and the controller is alive | Wait. Never start a second run on the same directory |
   | Phase `failing`: controller alive but a job already failed | Read `failed_jobs` now; letting it finish (keep-going) or stopping it yourself is the user's call. Then fix and `resume` |
   | Guard held, same host, controller dead | `python scripts/pipeline.py resume --config CONFIG --profile PROFILE` (records the interruption, then continues) |
   | Guard held on another host | Check that host (`ps -p PID`, or `squeue -j JOBID`); run `resume` there |
   | Guard owner unreadable | Inspect by hand and ask the user; nothing is automatic |
   | Release missing or does not verify | New run with a new `run.directory`; do not resume |
   | `CONFIG` changed since the run | New run with a new `run.directory` |
   | Failed or interrupted, nothing changed | `python scripts/pipeline.py resume --config CONFIG --profile PROFILE` |
   | Succeeded | Results in `RUN/results`, report in `RUN/report/index.html` |

   `next.command` already carries the `--profile` (and an explicit `--cores` or `--conda-prefix`)
   the latest attempt was started with; offer it unchanged. A run started without a profile resumes
   without one. If `next.why` says the attempt did not record them (an older release) or
   that the profile no longer exists, ask the user which profile the run uses and add it: a resume
   without one runs on the current machine with one core.

4. Before resuming, understand the failure. Start from `exit_class`, `exit_evidence` and
   `log_tails` of each entry in `failed_jobs`; they already include the Slurm state when `sacct`
   answered. Classify the cause:

   | Cause | Signs | Action |
   |---|---|---|
   | Out of memory / time limit | `exit_class` `oom` or `timeout` | Raise that rule's `mem_mb` or `runtime` in the profile's `set-resources`, then `resume` |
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

6. For a code defect or anything you cannot explain, create the standard support bundle:

   ```bash
   python scripts/pipeline.py diagnose --run RUN
   ```

   It writes `PROJECT/support/case-<time>/` (contents: [monitoring](monitoring.md)). Give the
   user the path of its `summary.md`; they review it before sharing anything. Then route to
   [virome-maintain](../../virome-maintain/SKILL.md).

## Input and disk preflight

`INT001`-`INT004` (corrupt gzip, unequal R1/R2 counts, unpaired read names, md5 mismatch) and `DSK001` (low disk) come from `check`/`run`/`resume` before any compute. Fix the file or free space as the NEXT line says. Results are cached under `PROJECT/.workflow/intake` and `.workflow/hashes`; `VIROME_FORCE_REHASH=1` re-reads everything ([preflight checks](../../../docs/usage/running.md#preflight-checks-and-caches)).

## If you see

- `IDN002`: the scientific identity changed since the run began. It covers the workflow code and
  module defaults as well as `CONFIG`, inputs and databases, so updating the checkout alone (even
  a change to an unrelated module) is enough. Inside Snakemake it shows as
  `IdentityError ... [IDN002] Scientific identity changed`. Ask the user which case applies:
  - Only the checkout was updated and the user wants to continue with the original code: start
    the run's own frozen release. Its path is `identity.release.path` in
    `python scripts/pipeline.py status --run RUN --json`; then
    `python RELEASE/scripts/pipeline.py resume --config CONFIG --profile PROFILE` (the same options
    as `next.command`). It runs the release's code and defaults, including defects fixed later.
    If it also refuses with `IDN002`, `CONFIG`, an input or a database changed: next case.
  - The new code is wanted for an unfinished run and `CONFIG`, inputs and databases are unchanged:
    ask the user, then `python scripts/pipeline.py resume --config CONFIG --adopt-release`. It is
    refused (`ADP002`-`ADP004`) when an environment, shared code or a module that already has
    products changed; then use the next case. In a locked project, `upgrade --accept` comes first.
  - The new code, `CONFIG`, inputs or databases are wanted: do not resume. Set a new
    `run.directory`, or reuse the finished products with `extend --from-run`. If only new modules
    were enabled on a finished run, use `add` ([adding-analyses](adding-analyses.md)).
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
