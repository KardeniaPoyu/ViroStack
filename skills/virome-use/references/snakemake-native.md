# Native Snakemake features

Read this when: you want a Snakemake feature (continue after a crash, run only part of the
workflow, retries, "why would this rerun?", a leftover lock), or someone suggests a Snakemake flag.

You need: the configuration `CONFIG` and its run directory `RUN`.

## How native flags reach Snakemake

`pipeline.py` builds the Snakemake command for you. Put any extra Snakemake flags after `--`:

```bash
python scripts/pipeline.py run --config CONFIG -- --retries 2 --show-failed-logs
python scripts/pipeline.py plan --config CONFIG -- --until build_viral_catalog
```

This works with `plan`, `run`, `resume` and `add`. A few flags are refused with `RUN008` because
they would rewrite recorded results, skip the workflow's checks or run part of the workflow without
recording it; the error names what to use instead (table at the end). Flags that only report
(`--dry-run`, `--summary`, `--dag`, `--lint` ...) work on `plan`. Abbreviations count as the full flag.

## I want to...

| Goal | Command | What Snakemake does underneath |
|---|---|---|
| Continue after a crash, a killed controller or a fixed transient error | `resume --config CONFIG --profile PROFILE` (the run's profile, as `status` prints it) | Reruns the same workflow in `RUN`: finished outputs are skipped, `--rerun-incomplete` (always on) redoes jobs that were cut off |
| Stop after a phase (wall-time limit, or to check results) | `run --config CONFIG --profile PROFILE --stage viruses`, later `resume --config CONFIG --profile PROFILE --stage annotate`, finally `resume --config CONFIG --profile PROFILE` | `--until stage_viruses`; see [staged-runs](staged-runs.md) |
| Run only up to one rule or file | `run --config CONFIG -- --until RULE_OR_FILE` | Only the jobs that rule/file depends on; no sibling branches. `status` then says `stage_complete` and `resume` continues. Not together with `--stage` |
| Retry flaky jobs (network, node hiccups) automatically | `run --config CONFIG -- --retries 2`, or `retries: 2` in the profile | Restarts a failed job up to N times |
| Let unrelated jobs continue after one fails | `run --config CONFIG --keep-going` | `--keep-going`; `status` reports `failing` while it runs |
| Print the tool log of a failed job on screen | `-- --show-failed-logs` | Prints the job's log file when it fails |
| See which outputs of an existing run are outdated, or every output with its state | The native command in [running](../../../docs/usage/running.md#native-snakemake) on the run's release, plus `--list-changes code` (or `params`, `input`) or `--summary` | Reads Snakemake's records in `RUN` and exits; nothing runs |
| Draw the workflow | `plan --config CONFIG -- --rulegraph` (Graphviz text) | Prints the graph; nothing runs |
| Rerun only on file dates, not on code/parameter changes | `-- --rerun-triggers mtime` | Changes what counts as outdated; use it only for an adopted release (`resume --adopt-release`), never to skip a rerun. Science changes still need a new run (`IDN002` guards that) |
| Remove a leftover Snakemake lock | `resume --config CONFIG --unlock` | `--unlock`, but only after the writer guard is gone and no Slurm job of the old attempt is alive |
| Limit how fast jobs are submitted | `max-jobs-per-timespan: 10/1s` in the profile | Throttles submission |
| Change memory or runtime of one rule | `set-resources:` in the profile ([slurm-and-profiles](slurm-and-profiles.md)) | `--set-resources RULE:mem_mb=...` |
| Split one slow step over many nodes | `modules.NAME.parameters.chunks.STEP: N` in `CONFIG`, for a step that has `chunks:` in its template | Scatter-gather into N chunk jobs, merged in order; a new run, since it changes the configuration |
| See how long each job took and how much memory it used | Read `RUN/logs/MODULE/...benchmark.tsv` next to the job's log | `benchmark:` on every rule |
| Submit many tiny jobs as one cluster job | `groups:` and `group-components:` in a private profile; for independent jobs of one rule also `slurm-array-jobs:` (official Slurm plugin only) | Job grouping or Slurm job arrays; see [fewer-submissions](fewer-submissions.md); pilot first |
| Preview any of the above | `plan --config CONFIG [same options and flags]` | `--dry-run` in a temporary directory |

Rule names for `--until` and `set-resources` are the `rule NAME:` lines of a `plan`.

## Refused flags and what to use instead

| Flag | Why it is refused | Instead |
|---|---|---|
| `--touch` | Marks outputs as up to date without running the tools | Let the job run; `status` explains why it is pending |
| `--forceall`, `--forcerun`, `--force` | Recomputes products this run already recorded | A recompute is a new run: new `run.directory`, or `extend --from-run RUN` |
| `--delete-all-output`, `--delete-temp-output`, `--cleanup-metadata`, `--drop-metadata` | Deletes outputs or the records that tell finished from broken files | Keep the run; use a new run directory for a clean slate |
| `--keep-incomplete` | Keeps partial outputs of failed jobs | `status --run RUN --json`; `resume` redoes cut-off jobs |
| `--batch`, `--omit-from`, `--allowed-rules`, targets typed on the command line | Deliver part of the run without recording which part, so status would call it finished | `--stage NAME`, or `-- --until RULE` (both recorded) |
| `--no-hooks` | Skips the workflow's own checks: no guard, identity or attempt record | Run without it |
| `--ignore-incomplete` | Trusts outputs of jobs that were cut off | `resume` redoes cut-off jobs |
| Report-only flags on `run`/`resume`/`add` | They run nothing, but those commands still freeze a release and record state | `plan --config CONFIG -- FLAG` |
| `--nolock` | Lets two controllers write one run | Wait for the running controller (`status`) |
| `--unlock` | Removes the lock without checking for a live controller | `resume --config CONFIG --unlock` |
| `--config`, `--configfile`, `--snakefile`, `--directory` | Bypasses the frozen configuration, release or run directory | Edit `CONFIG`, then `check` |
| `--software-deployment-method`, `--conda-prefix`, `--profile`, `--cores`, `--jobs` | Set by `pipeline.py` | The `pipeline.py` option of the same name, or the profile |
| `--set-scatter` | Changes chunk counts outside the recorded configuration | `modules.NAME.parameters.chunks.STEP` in `CONFIG` |

Calling `snakemake` directly on a frozen release is also possible; [running](../../../docs/usage/running.md#native-snakemake)
shows the command. The same checks run inside the workflow, but the refusals above do not.
