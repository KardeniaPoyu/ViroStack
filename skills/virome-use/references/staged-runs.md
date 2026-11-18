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
   wanted to see (for example `RUN/results/assembly/`). If the user wants a record that the stage
   was checked, accept it ([below](#accepting-a-stage)). Then run that command.

4. The last piece is `resume --config CONFIG` without `--stage`: it runs everything that is left.
   `status` then says `succeeded`. Only then does `add` accept new modules.

Skip stages you do not need: `resume --stage annotate` right after `reads` runs viruses, quantify
and annotate in one go.

## Accepting a stage

A record that a person checked a stage. It is the user's decision: show them the dry run first,
and write the record only when they say so.

```bash
python scripts/acceptance.py --run RUN --stage reads --dry-run
python scripts/acceptance.py --run RUN --stage reads --note "assembly sizes look right"
```

It checks every enabled module of the stage and of the stages before it: each status.json holds a
finished state, and each declared output exists and is a recorded, completed product. Then it writes
`RUN/stages/reads.accepted.json`: who and when, the run's release and configuration hash, each
module's state, and every checked file with its size. No rule reads this file, so writing it reruns
nothing. A record is never overwritten. `status` lists accepted stages.

It refuses while the run is running or after an interruption (`STG001`), when the stage is not
complete (`STG002`, with the problems listed), when the stage was accepted before (`STG003`), and for a
run started by a release that did not record its stage targets (`STG004`). A record says the workflow
delivered the stage; it is not scientific acceptance of the results.

## Coming from mp75 stages

mp75 had four stages. They map onto ViroStack stages like this:

| mp75 | What it ran | ViroStack stages |
|---|---|---|
| Stage 1 | read QC, host removal, assembly, per-sample viral detection | `reads`, then `viral_detection` (in `viruses`) |
| Stage 2 | CheckV filter, vOTU catalog, read mapping and abundance | rest of `viruses`, `quantify` |
| Stage 3 | annotation, hosts, functions, MAG steps | `annotate`, `mags` |
| Stage 4 | report tables and plots | `report` |

There is no gate file. In mp75, `stage1_gate.pass` was an input of every Stage 1 rule. It was made from
the checksums of about 30 code and configuration files. Any edit to one of them, or a start with
another configuration file, rewrote the gate, and Snakemake reran all of Stage 1. In ViroStack,
`check` and `plan` validate before the run, and a stage is only a stop (`--until`), not a file in the
job graph. The acceptance record above lives outside the job graph too; a test fails if a rule ever
reads it, or if one marker file made from no data becomes an input of rules of several modules.

Editing code does not rerun finished work. Each run starts from a frozen copy of the code, its
release, and keeps it. An edit to the checkout does not change that copy. `resume` from the edited
checkout refuses (`IDN002`) instead of rerunning anything; resuming with the run's own release goes
on unchanged. To use new code, start a new run with `extend --from-run RUN`, which reuses the finished
products the change does not affect.

Between pieces, do what mp75 did by hand, in this order: `status --run RUN` (wait for
`stage_complete`), look at the results, accept the stage if the user wants a record, then
`resume --config CONFIG --stage NEXT`.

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
