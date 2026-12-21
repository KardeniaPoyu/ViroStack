# Adding an analysis to finished work

Read this when: a run has finished and the user wants one more module on top of it, for example
annotation of an existing catalog or diversity from existing abundance, without recomputing
what is already done.

## Nothing else changes: `add` (same run)

1. Confirm the run is finished: `python scripts/pipeline.py status --run RUN --json` shows
   `phase: succeeded` and no guard.
2. In the run's own configuration `CONFIG`, enable the new module. Change nothing else.
3. Check, plan and append:

   ```bash
   python scripts/pipeline.py check --config CONFIG
   python scripts/pipeline.py plan --config CONFIG
   python scripts/pipeline.py add --config CONFIG --profile PROFILE
   ```

   `plan` shows the whole configuration; the jobs the run never did are what `add` runs in `RUN` as a
   new attempt. Pass the run's `--profile` (from `status`); without it `add` uses one core here.
4. `status --run RUN` lists the attempt with `appended: MODULE`.

If you see:
- `APP001`: the run is not finished or a guard is held. Follow `status`.
- `APP002` / `APP003`: something besides the new module changed (settings, samples, inputs,
  databases, or the code release). Use `extend` below; do not edit the old run.
- `APP004`: an existing product would change or did change. Stop and ask the user.
- `APP005`: `CONFIG` enables no new module.

## Other changes too: `extend` (new run)

You need:
- The finished source run `OLD_RUN` (for example `/data/study-a/runs/catalog-001`).
- A NEW editable configuration `NEW_IN` that asks for what the user wants: copy the source run's
  configuration, enable the extra module, and make the other changes.
- A new output configuration path `NEW_OUT` that does not exist yet, and a new run directory
  `NEW_RUN` (for example `runs/annotation-001`, relative to `project.root`).

Reuse conditions and limits: [recovery, section extend](../../../docs/usage/recovery.md#adding-a-module-with-other-changes-extend).
Which product feeds which input: [configuration](../../../config/README.md#product--input-bindings-for-extend).

### Steps

1. Confirm the source run is finished and idle, as above for `OLD_RUN`. If not, finish or
   recover it first ([failures-and-recovery](failures-and-recovery.md)).

2. Preview what would be reused. This writes nothing:

   ```bash
   python scripts/pipeline.py extend --from-run OLD_RUN --config NEW_IN --output NEW_OUT --run NEW_RUN --dry-run
   ```

   Expected: one screen with the modules kept, computed again (with the reason) and new, and what
   follows from it. `--detail` adds every reused file and every reason. Show it to the user. Ask before
   writing.

3. Write the new configuration (same command without `--dry-run`):

   ```bash
   python scripts/pipeline.py extend --from-run OLD_RUN --config NEW_IN --output NEW_OUT --run NEW_RUN
   ```

   It writes `NEW_OUT` (reused modules disabled, their products bound as read-only inputs),
   `NEW_OUT.reuse.json`, and, when a sample column is bound, `NEW_OUT.samples.tsv`.
   It never edits `NEW_IN` and never copies `.done`, PASS markers or Snakemake state.
   To insist on specific modules, add `--reuse MODULE [MODULE ...]`; it then refuses instead of
   skipping a module that cannot be reused.

4. Continue as for any new run, with `NEW_OUT` as the configuration:

   ```bash
   python scripts/pipeline.py check --config NEW_OUT
   python scripts/pipeline.py plan --config NEW_OUT
   python scripts/pipeline.py run --config NEW_OUT
   ```

   In the plan, the reused modules must not appear as jobs. Add `--profile` / `--cores` as usual.

5. Afterwards `python scripts/pipeline.py status --run NEW_RUN` lists the reused inputs and
   their source run.

### If you see

- `REU002`: the source run has a writer guard. Check it with `status` first; never reuse a run
  that may still be writing.
- `REU003`: the source module is not `completed`. Finish the source run, or enable the module in
  the new run instead.
- `REU004`: a product changed or is missing. Do not repair it by hand. Recompute it in the new run.
- `REU005` / `REU006`: choose a new `--output` (outside the repository and both runs) or a new `--run`.
- `REU007`: the new configuration differs (settings, inputs, databases, code) for that module.
  Either change it back, or let the new run recompute the module.
- `REU008`: the consumer in `NEW_IN` already names a different file. Empty that field and rerun.
- `REU009`: nothing could be reused. Read the reasons; or run `NEW_IN` as an ordinary new run.

## Good to know

- `extend` records where each reused product came from; copying old files into `inputs` by hand
  loses that record.
- A new module is never `resume`: it is `add` (nothing else changed) or `extend`.
- Different parameters for an already finished module are not an extension: that module is
  recomputed in the new run.
- Reuse compares inputs by content: a file that only moved is fine; a parameter file or candidate
  FASTA edited in place, or a sample that now reads other candidates (its own file instead of
  `inputs.viral_candidates`, or the reverse), is a difference.
- The Snakefile and `control/` code other than the input routing the modules call are not
  compared when judging reuse.
