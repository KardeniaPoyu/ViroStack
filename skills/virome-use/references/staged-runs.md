# Running in stages

Read this when: the cluster limits how long a job may run (for example 10 days), the user wants to
check results between phases, or a run should be submitted in several pieces.

You need: a configuration `CONFIG` that passes `check`, and for Slurm a working profile
([slurm-and-profiles](slurm-and-profiles.md)).

## What a stage is

A stage is a named stop. `config/stages.yaml` in the checkout lists them in order, each with its
modules:

`reads` (qc, host_filter, assembly) -> `viruses` (detection, quality, catalog, catalog checks) ->
`quantify` (abundance, diversity, per-sample summaries, profiles) -> `annotate` (annotation,
contamination flags, hosts, gene sharing, AMGs, functions, references) -> `mags` (MAG track) ->
`report` (summary, report).

`--stage NAME` runs everything enabled in `NAME` and in every stage before it, plus anything those
need from later stages, then stops. Disabled modules are ignored, so a stage with nothing enabled
finishes at once. If a module needs output of a later stage, `plan --stage NAME` lists those jobs
too: preview before you submit. The stage never changes results: it only decides when the controller stops.
The run directory, its identity and its outputs are the same as for one uninterrupted run.

## Steps

1. Preview each stop. Job counts per rule show how big each piece is:

   ```bash
   python scripts/pipeline.py plan --config CONFIG --stage reads
   python scripts/pipeline.py plan --config CONFIG --stage viruses
   ```

2. Start the first piece (with the user's go-ahead; with a Slurm profile this submits jobs):

   ```bash
   python scripts/pipeline.py run --config CONFIG --profile PROFILE --stage reads --detach
   ```

   Or put the same command in the controller's sbatch script, with the site's longest time limit.

3. When it ends, `status --run RUN --brief` shows `stage_complete` and its NEXT line names the
   next command, for example `resume --config CONFIG --stage viruses`. Check the results the user
   wanted to see (for example `RUN/results/assembly/`), then run that command.

4. The last piece is `resume --config CONFIG` without `--stage`: it runs everything that is left.
   `status` then says `succeeded`. Only then does `add` accept new modules.

Skip stages you do not need: `resume --stage annotate` right after `reads` runs viruses, quantify
and annotate in one go.

## When the time limit hits in the middle of a stage

The controller is killed; jobs it already submitted keep running on Slurm.

1. `status --run RUN` shows `interrupted` and lists the jobs that had not finished.
2. Run the same `resume ... --stage NAME` command again. It refuses with `IDN012` while jobs of the
   killed controller are still active, so two jobs never write the same files. Wait, or ask the
   user whether to `scancel` them. A controller that ran as an sbatch job on another node is
   recognised as gone once Slurm reports its job ended.
3. Finished outputs are kept; cut-off jobs are redone.

A single job that needs longer than the limit (for example one huge assembly) cannot be split by
stages; raise its `runtime` in the profile's `set-resources` up to the site's maximum, or ask the user.

## Other stops

- Any rule or file: `run --config CONFIG -- --until RULE` ([snakemake-native](snakemake-native.md)).
  `status` treats it like a stage stop.
- Different groupings: edit `config/stages.yaml` in the checkout. It is part of the code release,
  so a change applies to new runs; resuming an existing run with a changed file is refused (`IDN002`).
