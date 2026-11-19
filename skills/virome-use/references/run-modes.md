# Choose how to run on Slurm, with the user

Read this when: a project is about to submit its first Slurm job, `site.yaml` has no `slurm.run_mode`,
`doctor` reports the run mode, or the user asks whether to keep the controller on the login node,
run it as a job, or use one big allocation.

You need:
- A project made by `init` (it writes `site.yaml`) and the user at hand: every answer comes from them
  or their site's rules.

Owner documents: [slurm-and-profiles](slurm-and-profiles.md) (commands for each mode),
[fewer-submissions](fewer-submissions.md) (one allocation, groups, arrays), [staged-runs](staged-runs.md).

## Steps

Read `PROJECT/site.yaml` first. If `slurm.run_mode` is filled and `doctor --project PROJECT`
reports it `ok`, use that mode and do not ask again. Otherwise ask before the first submission.
Never pick the mode for the user, and never carry a site rule over from another site.

1. Ask the three site facts, one question at a time, and write each answer into `site.yaml`:
   - `jobs_may_submit_jobs`: may a running job call `sbatch`? Many sites forbid it.
   - `login_node_long_processes`: may a process run for days on a login node? Some sites kill them.
   - `max_user_jobs`: how many jobs may one user have queued or running at once?
2. Offer the modes those answers allow, with your recommendation first:

   | `run_mode` | What runs where | Needs | Good for |
   |---|---|---|---|
   | `login-controller` | The controller runs on the login node (`run --detach`, like `nohup`) and submits each job to Slurm as soon as its inputs exist | long login processes allowed | The usual choice: many samples, jobs spread over nodes |
   | `controller-job` | The controller is itself a small, long Slurm job that submits the others | a job may call `sbatch` | Sites that stop long login processes but let jobs submit jobs |
   | `one-allocation` | One large allocation; the controller runs inside it with the local profile and submits nothing | nothing special | A small per-user job limit, thousands of short jobs, or a stage that fits one node |
   | `mixed` | A mode per stage, for example one allocation for `viruses` and the login controller for annotation (`run --stage`, `resume --stage`; [staged-runs](staged-runs.md)) | what each part needs | Stages of very different shape |

3. Write the chosen mode into `site.yaml` as `slurm.run_mode`. For `mixed`, also record which stage
   uses which mode in `PLAN.md` under Decisions. Then run `doctor --project PROJECT`: it reports a
   mode that the recorded site rules forbid (for example `controller-job` where a job may not call
   `sbatch`) as `missing`.

## Commands per mode

- `login-controller`: option A in [slurm-and-profiles](slurm-and-profiles.md#keep-the-controller-alive).
- `controller-job`: option B there.
- `one-allocation`: option C, [fewer-submissions](fewer-submissions.md#option-c-one-allocation).
- `mixed`: end each part at a stage boundary with `run --stage NAME`, continue with `resume --stage NEXT`
  in the next mode ([staged-runs](staged-runs.md)).
