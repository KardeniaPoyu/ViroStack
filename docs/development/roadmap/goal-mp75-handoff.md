# Goal: continue an mp75 project in ViroStack from stage 2 (approved 2026-11-18)

A groupmate finished mp75 Stage 1 (reads, assembly, per-sample viral detection) on 2026-11-11 and
will run everything from Stage 2 on in ViroStack. Today the migration kit
(`毕设/风险项/07_mp75迁移到ViroStack/prepare_from_mp75.py`, outside this repository) only accepts a
run whose Stage 2 has finished. This goal makes the hand-over a supported feature of the main
program and gives runs mp75-style checkpoints without mp75's global gate.

The owner approved this goal and decisions D1-D4 on 2026-11-18. An agent works through it in order without asking again, inside the limits below,
ticks the boxes in the same commit as the work, and reports once at the end or at a stop condition.

## Background (checked 2026-11-18)

- mp75 problem: `stage1_gate.pass` is an input of every Stage 1 rule and depends on the SHA-256 of
  ~30 code and configuration files (`PROVENANCE_FILES`, `rerun-triggers: mtime`). Any edit to any of
  them, or a second launch with another configuration file, rewrites the gate, and Snakemake
  reruns all of Stage 1.
- ViroStack already has: named stops (`config/stages.yaml`, `run/resume --stage`, which is `--until`;
  no marker files), validation before the run (`check`, `plan`) instead of a marker file in the DAG,
  a frozen release per run, per-module reuse identity (`extend`), and samples-table columns
  `contigs` and `viral_candidates` to start from existing assemblies or candidates.
- mp75 Stage 1 per-sample outputs (GitHub main `03_viruses.smk`, `01_reads.smk`, `02_assembly.smk`):
  `samples/<s>/02_host_filter/analysis_{1,2}.fq.gz` (or `01_qc/clean_*`),
  `samples/<s>/03_assembly/final.contigs.fa`,
  `samples/<s>/04_viral_detection/viral_candidates.fa` (union of VIBRANT and VirSorter2 candidates and
  DeepVirFinder predictions, with `viral_candidates.provenance.tsv`).
- Snakemake SLURM plugin documentation (read 2026-11-18): running the main process on a login node
  is "generally acceptable"; running the SLURM executor inside a SLURM job "can lead to unpredictable
  behavior"; `group:`/`--group-components` bundle rule instances into one job; `--slurm-array-jobs`
  submits many instances of a rule as one array (group jobs cannot be arrays).

## Decisions proposed (owner confirms by approving this goal)

- D1 The import is a main-program feature (`init` option), not a side script; the side script in
  `毕设/` becomes a thin pointer to it. Imported files are read in place, never copied or modified.
- D2 Imported Stage 1 candidates enter as given (`viral_candidates` column); ViroStack runs its own
  CheckV (`viral_quality`) and clustering. The methods text says the candidates came from mp75 Stage 1.
- D3 A recipe `mp75-continuation` copies mp75's frozen 2026-09-08 settings where ViroStack has the
  same setting (for example vOTU ANI 95 %, CheckV database v1.5, minimum lengths); every setting is
  listed as same / different / not available. Defaults of other recipes do not change.
- D4 A stage acceptance record is written outside the DAG and is never an input of any rule.

## Tasks

Names as built: the recipe is `mp75-compatible` (it mirrors mp75's whole method, so it also starts
new projects); stage acceptance is `scripts/acceptance.py --run RUN --stage NAME`; the Slurm guidance
is in `skills/virome-use/references/fewer-submissions.md`. Open points: risks R18–R20.


- [x] T1 `init --from-mp75 MP75_RUN --from-stage {stage1,stage2}` (with `--recipe`). stage1 fills
      `read1`, `read2`, `contigs`, `viral_candidates` and disables qc, host_filter, assembly and
      viral_detection; stage2 also binds the catalog, clusters, members and abundance matrices as the
      side script does today. Checks every file exists and is non-empty, sample sets agree, refuses to
      overwrite, and records the source (path, size, mtime, SHA-256 of small tables) in
      `PROJECT/inputs/imported-from-mp75.json`. Pilot subset options as in the side script.
      Accept: mock mp75 run fixtures (stage1-only and stage2-finished) pass `check` and `plan`; the
      plan contains no qc/host_filter/assembly/viral_detection jobs; missing or empty files raise a
      coded error with NEXT; tests fail without the feature.
- [x] T2 Recipe `config/recipes/mp75-continuation.yaml` per D3, with the comparison table in
      `docs/usage/` (Chinese summary in `quickstart.zh.md`). Accept: `init --recipe mp75-continuation`
      passes `check`; a test compares the recipe's values with the values recorded from the mp75
      frozen configuration; CHANGELOG lists it under method (new recipe, existing ones unchanged).
- [x] T3 Stage acceptance: `status --run RUN --stage NAME --accept` (or `scripts/acceptance.py
      --stage`) checks that every enabled module of the stage finished with status PASS and its
      required outputs exist, then writes `RUN/stages/NAME.accepted.json`. Accept: writing the record
      changes no plan (fingerprints identical); a conformance test fails if any rule input is a file
      under `RUN/stages/` or another run-wide marker shared by all modules.
- [x] T4 `staged-runs.md`: a short section "coming from mp75 stages" (stage map mp75 -> ViroStack,
      why no gate file, how to check between stages). Accept: skill reference test passes.
- [x] T5 Slurm guidance in `slurm-and-profiles.md` and `profiles/README.md`: controller on the login
      node with `--detach` is the standard (plugin docs), option B unchanged, new option C "one
      allocation" (`run --profile local` inside one sbatch, with the trade-offs), and when to use
      `groups`/`group-components` or `--slurm-array-jobs` (per-user job limits); check that the pinned
      plugin version supports array jobs before naming the flag. Commented examples in
      `profiles/site.example/config.yaml`. Accept: fingerprints unchanged; skill reference test passes.
- [x] T6 Update the migration guide in `毕设/风险项/07_mp75迁移到ViroStack/README.md` to the new
      entry (stage1 and stage2 cases); mock-run `check`/`plan` once more.
- [x] T7 Full `scripts/check.py`, work plan, CHANGELOG, evidence rows (all L1/L2: no real data); one
      report to the owner.

## Limits (ask the owner first)

Server access, environment builds, downloads, job submission, deleting results, pushing, and any
change to the method of a module already verified on real data.

## Stop conditions

- The mp75 output layout on the groupmate's run differs from GitHub main (the owner must send
  `git log -1` and a directory listing from that run): stop T1 and report.
- A D3 setting cannot be matched without changing a module's method: list it, do not change the module.
