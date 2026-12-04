# Slurm and execution profiles

Read this when: the user runs on an HPC cluster with Slurm, wants to change memory, runtime,
threads, partition or account, or asks how to keep a long run alive.

You need:
- A working local setup first: `check` passes for `CONFIG` (see [first-run-local](first-run-local.md)).
- Account, partition and run mode ([run-modes](run-modes.md)) from the user; never guess or copy them.
- The controller environment with the Slurm executor plugin installed
  ([environment specs](../../../workflow/envs/README.md)), and `conda` on `PATH`.
- All compute nodes must see the checkout release, project, environments and databases at the same paths.
- The user's permission before `run`: with a Slurm profile, `run` submits jobs.

Owner documents: [profiles](../../../profiles/README.md), [running](../../../docs/usage/running.md).

## Which profile

| Profile in `profiles/` | Use when | Verified so far |
|---|---|---|
| `local/` | One machine, no scheduler | The local executor ran the end-to-end HPC test inside a Slurm allocation |
| `slurm/` | Normal Slurm site; uses the official Slurm executor plugin | No recorded run yet |
| `slurm-generic/` | The site rejects the official plugin's submissions; needs `configure.py` (step 7) | Two synthetic QC pilots on one site; the only recorded Slurm submissions |
| `site.example/` | A template showing every field to replace; never submit it unchanged | Template only |

The third column comes from [evidence](../../../docs/development/evidence.md#workflow-wide-records).
It is not a reason to pick a different profile: start with `slurm/` and fall back to
`slurm-generic/` if the site rejects its submissions. On a new site, run a one- or two-sample
pilot first, whichever profile you use.

## Steps

1. Copy the profile into the project. Never edit the profile inside the checkout.

   ```bash
   mkdir -p /data/study-a/profiles
   cp -r profiles/slurm /data/study-a/profiles/slurm
   ```

2. Edit `/data/study-a/profiles/slurm/config.yaml`. Add the account and partition under
   `default-resources`, as `profiles/site.example/config.yaml` shows:

   ```yaml
   default-resources:
     slurm_account: THE_USERS_ACCOUNT
     slurm_partition: THE_USERS_PARTITION
     mem_mb: ...      # keep the copied value unless the user decides otherwise
     runtime: ...
   ```

   If any `REPLACE_WITH_` text is left in the file, stop: the profile is not ready.

3. Know what each field means:

   | Field | Meaning |
   |---|---|
   | `jobs` | Most Slurm jobs submitted at the same time |
   | `cores` | Local executor: total CPU cores. With Slurm: most cores requested by all running jobs together |
   | `local-cores` | Cores on the controller host for `localrule` jobs |
   | `resources` | Global caps shared by all jobs, for example `sample_slots` (heavy per-sample jobs at once) or `mem_mb` (total MB of all running jobs) |
   | `default-resources` | Per-job values for rules that do not set their own: `mem_mb` in MB, `runtime` in minutes, account, partition |
   | `set-resources` | Per-rule override of `mem_mb` or `runtime`, keyed by rule name |
   | `set-threads` | Per-rule thread override. Thread changes may change results; do not use them to retry the same run |
   | `latency-wait` | Seconds to wait for files to appear on a shared filesystem |

   `pipeline.py` passes `--cores` only if you give `--cores N`; with a profile and no `--cores`,
   the profile decides. Other Snakemake flags go after `--` (for example
   `run --config CONFIG --profile PROFILE -- --retries 2`); `pipeline.py` refuses a few of them
   (`--jobs`, `--profile`, `--force` ...) with `RUN008` and names what to use instead
   ([snakemake-native](snakemake-native.md)). Settings you want on every run, such as `jobs`,
   `retries` or `latency-wait`, belong in the profile.

4. Find rule names for `set-resources` in the `plan` output (`rule NAME:` lines) or in the
   [module map](../../../docs/development/module-map.md). Example with the mapping form:

   ```yaml
   set-resources:
     assemble_reads:
       mem_mb: NEW_VALUE_IN_MB
       runtime: NEW_VALUE_IN_MINUTES
   ```

   Change `mem_mb`/`runtime` only. These are scheduling-only and allowed when retrying a run.

5. Temporary files: every shell job already sets `TMPDIR` to `RUN/work/tmp`. Do not add a
   global `tmpdir` resource that points all jobs at one shared directory.

6. Preview with the profile. This needs `conda` on `PATH`, because the profile selects Conda:

   ```bash
   python scripts/pipeline.py plan --config CONFIG --profile /data/study-a/profiles/slurm
   ```

7. Only for `slurm-generic`: the profile must be generated for one frozen release, and both
   `plan` and `run` must be started from that release's `scripts/pipeline.py`. Follow the
   commands in [profiles](../../../profiles/README.md#cluster-generic-slurm-adapter) exactly.
   If you start `run` from the checkout instead, it freezes a different release and you get `PRF003`.

8. Start the controller (step "Keep the controller alive" below), then run:

   ```bash
   python scripts/pipeline.py run --config CONFIG --profile /data/study-a/profiles/slurm
   ```

## When an allocation has idle CPUs

In `one-allocation` mode, Slurm reserves CPUs for the whole job and the local executor uses
the profile's `cores` as its total scheduling budget. Each rule still requests its own
`threads`. For example, `--cpus-per-task=96` and `cores: 96` leave spare capacity when
`host_prediction` runs with `threads: 8`. The launcher passes that value to iPHoP, and its
genome BLAST uses eight threads. The `threads` value is the allocation to the rule. A
tool's CPU use can vary between its computation and I/O phases.

A single-node allocation can run several ready rules locally. A profile that explicitly
limits execution to one rule at a time will leave spare CPUs idle until that rule finishes.

1. Check the job's allocation with `sacct -j JOB_ID --format=JobID,AllocCPUS,NNodes`.
2. Run `python scripts/pipeline.py plan --config CONFIG --profile PROFILE` with the project
   profile you intend to use. Check each costly rule's `threads:` line. A rule with one
   thread can appear without a `threads:` line. A sharded or per-sample rule appears once
   for each task, and the listed thread count applies to each task.
3. If a live rule looks slow, compare the execution log's thread count with the tool's
   command or log. The plan and execution log show what was requested. CPU measurements
   show how much the tool used.
4. To test a different thread count, add `set-threads` to the copied project profile for a
   new pilot or run. For example, this requests 16 threads for the host prediction rule.

   ```yaml
   set-threads:
     host_prediction: 16
   ```

   Preview again, then compare elapsed time, peak memory and outputs in a small pilot.
   Check the tool's own worker limits. For iPHoP, the number of WIsH workers matters
   alongside the BLAST thread count.

## Keep the controller alive

`pipeline.py run` is the controller. It must keep running until all jobs finish, which can take
days. If it dies, no new jobs are submitted and the run stops in an unclear state.

- Option A, `login-controller` (standard, the model the Slurm plugin documents; use it when the site allows long
  processes on login nodes): add `--detach` to `run` or `resume`. It is like `nohup`, plus run
  bookkeeping. The controller runs in its own session, so closing the terminal or losing the
  SSH connection does not stop it. Its log is
  `RUN/.snakemake/controller/controller.log`; `status` shows the pid and log path. Write down
  that node's hostname (`hostname`). `tmux` or `screen` on a login node work too.
  Some sites kill background processes on login nodes; then use option B.
- Option B, `controller-job`: submit the controller itself as a small, long Slurm job, only where `site.yaml`
  records `jobs_may_submit_jobs: true`. Values in CAPITALS come from the user or site policy.

  ```bash
  #!/bin/bash
  #SBATCH --job-name=virome-controller
  #SBATCH --cpus-per-task=1
  #SBATCH --mem=CONTROLLER_MEMORY
  #SBATCH --time=CONTROLLER_TIME_LIMIT
  #SBATCH --account=THE_USERS_ACCOUNT
  #SBATCH --partition=THE_USERS_PARTITION
  cd /path/to/workflow-checkout
  python scripts/pipeline.py run --config CONFIG --profile /data/study-a/profiles/slurm
  ```

  Activate the controller environment inside the script the way the site requires.

- Option C, `one-allocation`: one allocation with a local profile, for sites with small per-user job limits.
  See [fewer-submissions](fewer-submissions.md). Ask the user first.
- If the controller died anyway, `status` reports it; its NEXT `resume` keeps the run's `--profile`
  (without one the rest runs here with one core). Do not start a second controller while `running`.
- `--keep-going` (flag or profile) keeps unrelated jobs running after a failure, so a failure
  on day 1 can stay hidden until day 3. `run` prints a warning; `status` reports phase
  `failing` as soon as any job has failed. Check `status` early.

The run's writer guard (`RUN/.writer/owner.json`) records the controller's host, pid and Slurm
job ID. Never start a second controller for the same run while the first may be alive.
Follow a Slurm run only through `status` ([monitoring](monitoring.md)): it already reads the
Slurm job ids from Snakemake's log and asks `sacct`, including for a controller run as a job.

## If you see

- `PRF001`: the profile path is wrong. Pass the directory that contains `config.yaml`.
- `PRF003`: a `slurm-generic` profile belongs to another release. Generate a new one (step 7).
- `IDN006`: Slurm submission evidence is unclear. Check `squeue`/`sacct` for the job in the
  receipt, keep all files, and ask the user.
- Jobs fail with Slurm state `OUT_OF_MEMORY` or `TIMEOUT`: see
  [failures-and-recovery](failures-and-recovery.md) (raise `mem_mb`/`runtime`, then `resume`).
- The controller died: run `python scripts/pipeline.py status --run RUN --json` and follow it.
  `resume` clears a stale guard only on the host recorded in the guard. With option B, that is a compute
  node, so the guard may only be cleared from that node. Whether submitted jobs keep running
  after the controller exits depends on the site; ask the user or administrator.

For few allowed jobs, job groups or arrays: [fewer-submissions](fewer-submissions.md).
The QC pilot is the only Slurm run so far ([evidence](../../../docs/development/evidence.md)).
