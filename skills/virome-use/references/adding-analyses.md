# Adding an analysis to finished work

Read this when: a run has finished and the user wants one more module on top of it, for example
annotation of an existing catalog or diversity from existing abundance, without recomputing
what is already done.

You need:
- The finished source run `OLD_RUN` (for example `/data/study-a/runs/catalog-001`).
- A NEW editable configuration `NEW_IN` that asks for what the user wants: copy the source run's
  configuration, enable the extra module, and leave everything else the same.
- A new output configuration path `NEW_OUT` that does not exist yet, and a new run directory
  `NEW_RUN` (for example `runs/annotation-001`, relative to `project.root`).

Owner document: [recovery, section extend](../../../docs/usage/recovery.md#adding-a-module-to-finished-work-extend).
Which product feeds which input: [configuration](../../../config/README.md#product--input-bindings-for-extend).

## Steps

1. Confirm the source run is finished and idle:

   ```bash
   python scripts/pipeline.py status --run OLD_RUN --json
   ```

   `phase` must be `succeeded` and there must be no guard. If not, finish or recover it first
   ([failures-and-recovery](failures-and-recovery.md)).

2. Preview what would be reused. This writes nothing:

   ```bash
   python scripts/pipeline.py extend --from-run OLD_RUN --config NEW_IN --output NEW_OUT --run NEW_RUN --dry-run
   ```

   Expected: a list of reused modules and a "Not reused" list with a reason for each.
   Show both lists to the user. Ask before writing.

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

## If you see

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

## Do not

- Do not copy files of the old run into `inputs` or the sample table by hand to skip checks.
- Do not use `resume` for a new module. A new module is always a new run.
- Different parameters for an already finished module are not an extension: that module is
  recomputed in a new run.

## Limits (stated by the owner document)

Reuse compares recorded settings, input hashes, database receipts and the module's code files.
Changes to the Snakefile, `control/` code or shared helpers outside the module map are not compared.
