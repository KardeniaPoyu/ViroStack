# Using the cores you were given

Read this when: a run on one large allocation (or any Slurm run) leaves most cores idle, the user asks how
many cores a step uses, or you are about to propose a profile for a pilot or a full run.

You need: the profile ([slurm-and-profiles](slurm-and-profiles.md)), the Slurm allocation the user has, and
`pipeline.py plan` with the intended profile.

Three separate numbers decide how many cores work
at once, and each is set in a different place:

| Number | Set by | Where to confirm it |
|---|---|---|
| The allocation or node | The Slurm request (`--cpus-per-task`, a whole node) | `scontrol show job JOBID` or `sacct` |
| Snakemake's total budget | `cores` in the profile, or `--cores N` | The profile file; `pipeline.py plan` |
| Threads of one rule and its tool | The rule's default, `set-threads`, and the tool's own flag (for example `blastn -num_threads`) | `plan` shows the rule's threads; the job's log or `ps` shows what the tool was started with |

A single-slot profile (`resources: sample_slots: 1`) and a single-node allocation are separate
choices. With one large allocation and one slot, heavy rules run one after another and each uses only
its own thread count, so the other cores of the allocation sit idle. Before a full run: run `plan`
with the profile you intend to use; look at the threads of the expensive rules; after the first
heavy rule of a pilot has started, compare the threads its tool really uses with the allocation.
If many cores idle, raise `sample_slots` or the rule's threads, then check memory (`mem_mb`), any
tool-specific worker limit and a small output before scaling up. Per-rule threads in a profile, for a
**new** pilot or run only (take the rule names from `plan`):

```yaml
set-threads:
  - RULE_NAME=THREADS
```

Thread changes may change results and the workflow's defaults are not changed by this; record the
change with the run. Do not change threads of a run that has already produced results.
