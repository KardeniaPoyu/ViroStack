# First run on one Linux machine

Read this when: a user starts their first project, usually "paired reads to vOTU catalog and
abundance", and wants to run on one machine (a workstation or one compute node).

You need:
- The workflow checkout. Run every command below from its top directory.
- The controller environment active: `snakemake --version` must print the version pinned in
  [environment specs](../../../workflow/envs/README.md). Otherwise you get `CFG003`.
- `conda` (or mamba) on `PATH` for `prepare --execute` and `run`.
- Linux x86_64 for `prepare --execute`, `run` and `resume`. `init`, `check` and `plan` work wherever the controller environment and conda are installed.
- A project directory OUTSIDE the checkout, for example `/data/study-a`.
- The user's permission before downloads and before `run`.

In the commands, replace `/data/study-a` with the user's project directory and `CONFIG` with
`/data/study-a/configs/reads-to-votu-abundance/config.yaml`.

## Steps

1. Create the project from the recipe:

   ```bash
   python scripts/pipeline.py init --project /data/study-a --recipe reads-to-votu-abundance
   ```

   Expected: one line telling you to read `/data/study-a/NEXT-STEPS.md`. It writes
   `samples.tsv`, `NEXT-STEPS.md`, `site.yaml`, `PLAN.md`, `configs/reads-to-votu-abundance/config.yaml` and
   `configs/reads-to-votu-abundance/databases.yaml`. Nothing is run.
   - If you see `PRJ001` (refusing to overwrite): the project already exists. Do not delete it.
     Use the existing files or ask for a new directory.
   - If you see `PRJ003` (unknown recipe): the message lists the valid recipe names.
   - For a different starting point (assemblies, a catalog), read [configuring](configuring.md).

2. Fill `/data/study-a/samples.tsv`. It is tab-separated with the header
   `sample  read1  read2  contigs  viral_candidates`. One row per sample. Put absolute paths of
   the paired FASTQ files in `read1` and `read2`. Leave `contigs` and `viral_candidates` empty.
   Sample IDs use letters, digits, `.`, `_` or `-` and start with a letter or digit.

3. Optional choices in `CONFIG` (comments in the file mark the lines):
   - Without DeepVirFinder: set `deepvirfinder: false`. The `dvf_models` database is then not needed.
   - Host reads present: enable `host_filter` and give the host FASTA as the comment says.

4. Check the configuration and databases:

   ```bash
   python scripts/pipeline.py check --config CONFIG
   ```

   Expected: JSON on stdout with `modules`, `targets`, `requirements` and `missing_paths`.
   Exit code 0 means every configured path exists. Exit code 2 means something is missing.
   - If stderr starts with `DATABASES:`, follow [databases](databases.md), then rerun `check`.
   - If you see `ERROR [CFG...]`: fix the field named in the message in `CONFIG`. Do what `NEXT:` says.
   - If `missing_paths` lists read files: fix the paths in `samples.tsv`.

5. Preview the computation:

   ```bash
   python scripts/pipeline.py plan --config CONFIG
   ```

   Expected: a `Job stats:` table (rule name and count) and one block per job.
   Check that every enabled module appears and no disabled module appears.
   If it prints `WARNING: the plan below cannot run yet.`, some paths are still missing; go back to step 4.
   How to read the plan: [snakemake-for-users](snakemake-for-users.md).

6. Create the Conda environments (needs network access to Conda channels; ask the user first):

   ```bash
   python scripts/pipeline.py prepare --config CONFIG --execute
   ```

   Environments go to `/data/study-a/.workflow/environments` unless you pass `--conda-prefix DIR`.
   After creation each environment is smoke-tested once (commands in `workflow/envs/smoke.yaml`,
   result in `/data/study-a/.workflow/environments/smoke.json`, keyed by the environment YAML
   content). A broken tool stops with `ENV001`, naming the environment and command.
   - If you see `RUN004`: this machine is not Linux x86_64. Move to a Linux x86_64 host.

7. Decide the machine limits before running. Without a profile, `--cores N` limits CPU only;
   Snakemake does not limit total memory. To limit memory, copy the local profile and edit it:

   ```bash
   mkdir -p /data/study-a/profiles
   cp -r profiles/local /data/study-a/profiles/local
   ```

   In `/data/study-a/profiles/local/config.yaml` set `cores` to the CPUs you may use and
   `resources: mem_mb` to the memory in MB you may use. A rule that asks for more `mem_mb` than
   this limit cannot be scheduled; lower it with `set-resources` only if the user agrees.
   Details: [slurm-and-profiles](slurm-and-profiles.md).

8. Optional rehearsal, before a long run: `run --rehearse` runs the whole selected DAG on the
   first `--rehearse-pairs` read pairs of each sample (default 20000) in a separate area
   `/data/study-a/.workflow/rehearsal/`; the real run directory is not touched. It surfaces
   summary, gate and wiring errors before the long run, but it still runs the whole selected DAG, so it
   needs the environments and databases and is real work: estimate it first ([estimating-work](estimating-work.md)). Limits: only the read columns
   are subsampled, databases and contigs are used as given, and a pass checks wiring, not
   science.

9. Run (only with the user's permission). Add `--detach` (or use `tmux` or `screen`), because the
   run stops if your terminal closes:

   ```bash
   python scripts/pipeline.py run --config CONFIG --profile /data/study-a/profiles/local
   ```

   Or without a profile: `python scripts/pipeline.py run --config CONFIG --cores 8`.
   `run` freezes a code release under `/data/study-a/.workflow/releases`, freezes the
   configuration, and then runs Snakemake inside `run.directory` (default
   `/data/study-a/runs/run-001`).
   - If you see `IDN003`: set a new `run.directory` in `CONFIG`; do not delete the old one.
   - If you see `IDN002`: follow its entry in [failures-and-recovery](failures-and-recovery.md#if-you-see).
   - If a job fails: read [failures-and-recovery](failures-and-recovery.md).

10. Confirm the result:

   ```bash
   python scripts/pipeline.py status --run /data/study-a/runs/run-001
   ```

   Expected for success: the latest attempt `succeeded`, and `NEXT:` points at
   `RUN/results` and the report `RUN/report/index.html`. Find files with
   [outputs](../../../docs/usage/outputs.md).

## Report to the user

Say which steps you ran, which you only proposed, and the run directory.
