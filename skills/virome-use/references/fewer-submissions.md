# Fewer, bigger submissions

Read this when: the site limits how many jobs one user may have at once (some sites
allow only a few), the run has thousands of short jobs, or the user asks about "one big
allocation", job groups or job arrays.

You need:
- The Slurm basics from [slurm-and-profiles](slurm-and-profiles.md) (a profile copy, account and partition).
- The user's permission before anything is submitted. Every example here submits jobs.
- A one- or two-sample pilot first ([estimating-work](estimating-work.md)). Groups and arrays have no recorded run; option C is recorded in [evidence](../../../docs/development/evidence.md#workflow-wide-records).

Owner documents: [profiles](../../../profiles/README.md), [running](../../../docs/usage/running.md).

## Which one

1. Few jobs allowed, many small jobs: option C below (one allocation).
2. Many short jobs on the official Slurm profile: job groups.
3. Many independent jobs of one rule, and the site counts an array as one job: job arrays.
4. `slurm-generic/` has no arrays (its `submit.py` submits one `sbatch` per job). Use groups or option C there.

## Option C: one allocation

Ask the user first. Request one large allocation and run the controller with a local profile
inside it. Nothing is submitted from inside the job, so the plugin's warning about running the
Slurm executor inside a Slurm job does not apply. Copy `profiles/local/` into the project and set
`cores` and `resources: mem_mb` to match the allocation. Account and partition go in the
`#SBATCH` lines. Values in CAPITALS come from the user or site policy.

```bash
#!/bin/bash
#SBATCH --job-name=virome-run
#SBATCH --cpus-per-task=ALLOCATION_CORES
#SBATCH --mem=ALLOCATION_MEMORY
#SBATCH --time=ALLOCATION_TIME_LIMIT
#SBATCH --account=THE_USERS_ACCOUNT
#SBATCH --partition=THE_USERS_PARTITION
cd /path/to/workflow-checkout
python scripts/pipeline.py run --config CONFIG --profile /data/study-a/profiles/local
```

Choose it when the per-user job limit is small, when many small jobs make Slurm overhead
dominate, or when only the queue for big nodes is short. Costs:
- No queueing per job and no job-count limit, but also no spreading over nodes.
- Cores sit idle when the DAG narrows, for example during one large assembly.
- One wall-time limit covers everything. If it ends first, the run is left interrupted.
  Use `run --stage NAME` to end each allocation at a stage boundary and `resume --stage NEXT`
  in the next one ([staged-runs](staged-runs.md)).
- The writer guard records the allocation's Slurm job ID, so `status` can tell a live controller
  from a dead one.

## Job groups

Snakemake bundles N connected pieces of the DAG into one Slurm job. Group resources are summed
for jobs that can run in parallel and the largest is taken for jobs in series (runtime works the
other way round). Check them with `plan`, and raise `set-resources` if needed. In local mode,
group definitions are ignored.

## Job arrays

The official Slurm plugin has `slurm-array-jobs` (rule names, or `all`) and `slurm-array-limit`
(default 1000 tasks per `sbatch`); the pinned version is in
[environment specs](../../../workflow/envs/README.md). A rule with one job cannot be an array.
Group jobs cannot be array jobs. Arrays add some synchronisation overhead. Whether an array
counts as one job against `MaxSubmitJobs` or `MaxJobs` depends on the site, and many sites count
each task. Ask the site; do not promise it.

## Profile lines

The same lines, commented out, are in `profiles/site.example/config.yaml`. Rule names come from
the `plan` output.

```yaml
# Bundle 25 qc_reads jobs per Slurm job.
groups:
  qc_reads: qc_group
group-components:
  qc_group: 25

# Or submit this rule's jobs as arrays of at most 100 tasks.
slurm-array-jobs: qc_reads
slurm-array-limit: 100
```

Do not use groups and arrays on the same rule. The test suite does not exercise either. Pilot on
one or two samples, check `status` and the job resources in `sacct`, then use them on the full
project.
