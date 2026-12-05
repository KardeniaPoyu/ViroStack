# Rule threads inside a Slurm allocation

Read this when: a rule uses fewer CPUs than the job reserved, or you want to tune thread counts
for a new run in one allocation.

You need: the job ID, the project profile and the execution log or pre-run plan. For the
allocation and profile setup, see [Slurm and execution profiles](slurm-and-profiles.md).

## Diagnose idle CPUs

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

   Thread changes may change results (for iPHoP, the batch groups and WIsH workers follow the thread count), so
   use `set-threads` only for a new pilot or run and record it with the run; never on a run that already has
   results.
   Preview again, then compare elapsed time, peak memory and outputs in a small pilot.
   Check the tool's own worker limits. For iPHoP, the number of WIsH workers matters
   alongside the BLAST thread count.
