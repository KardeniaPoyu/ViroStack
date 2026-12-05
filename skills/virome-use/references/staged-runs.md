# Running in stages

Read this when: the cluster limits how long a job may run (for example 10 days), the user wants to
check results between phases, or a run should be submitted in several pieces.

You need: a configuration `CONFIG` that passes `check`, and for Slurm a working profile
([slurm-and-profiles](slurm-and-profiles.md)).

## A pilot is real work

A pilot (a few samples, `--pilot-samples`) is not a light check. It still builds every tool environment
the enabled modules need, registers databases, plans hundreds of jobs and runs the slow tools (host
prediction, catalog BLAST, mapping) on real data. Before proposing or submitting one, tell the user in
one message: which environments will be built and whether they already exist; which databases it needs;
which steps are slow, with times from earlier runs' `*.benchmark.tsv` files when there are any
(otherwise say there is no record and use `plan` for the job counts); how many cores and how much memory
it asks for. Do not call it small or quick before that. Ask first, as for any submission.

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
   next command, for example `resume --config CONFIG --profile PROFILE --stage viruses`: it keeps the
   profile (and an explicit `--cores`) the piece was started with. Without the profile the next piece
   would run on the login node with one core. Check the results the user
   wanted to see (for example `RUN/results/assembly/`). If the user wants a record that the stage
   was checked, accept it ([below](#accepting-a-stage)). Then run that command.

4. The last piece is `resume --config CONFIG --profile PROFILE` without `--stage`: it runs everything
   that is left.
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

## Coming from another staged workflow

Another workflow may have finished the first part of the project in its own stages. Map each of its
stages onto the ViroStack modules that do the same work (the list above says which modules each
ViroStack stage holds), then import what it finished with `init --import-layout`
([configuring](configuring.md)). The layout's `replaces` lists those modules; the ViroStack stages
that hold only replaced modules then finish at once.

There is no gate file. Some workflows make one marker file from the checksums of their code and
configuration files and make it an input of every rule of a stage, so any edit, or a start with another
configuration file, reruns the whole stage. In ViroStack, `check` and `plan` validate before the run,
and a stage is only a stop (`--until`), not a file in the job graph. The acceptance record above lives
outside the job graph too; a test fails if a rule ever reads it, or if one marker file made from no
data becomes an input of rules of several modules.

Editing code does not rerun finished work. Each run starts from a frozen copy of the code, its
release, and keeps it. An edit to the checkout does not change that copy. `resume` from the edited
checkout refuses (`IDN002`) instead of rerunning anything; resuming with the run's own release goes
on unchanged. To use new code, start a new run with `extend --from-run RUN`, which reuses the finished
products the change does not affect.

Between pieces, in this order: `status --run RUN` (wait for `stage_complete`), look at the results,
accept the stage if the user wants a record, then `resume --config CONFIG --profile PROFILE --stage NEXT`
(the NEXT line of `status`).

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
