# Running locally or on Slurm

Start with [project organization](projects.md), [configuration](../../config/README.md), [environments](../../workflow/envs/README.md) and [database preparation](databases.md). Only read the module instructions relevant to the selected analysis.

## Before execution

1. Confirm the code version, configuration entrypoint, project root and new run directory.
2. Check the sample table and imported input type. Viral candidates and an existing catalog are different inputs.
3. Validate the configuration and inspect the actual dry-run. Confirm disabled modules do not appear among pending jobs.
4. Prepare the selected rule environments and references. `prepare --execute` also runs the per-environment smoke commands in `workflow/envs/smoke.yaml` once per environment content and records them in `.workflow/environments/smoke.json`; this shows that each tool starts, not that results are right.
5. Select a local or private site profile with an appropriate resource budget.

```bash
python scripts/pipeline.py check --config /data/study-a/configs/viral-catalog/config.yaml
python scripts/pipeline.py plan --config /data/study-a/configs/viral-catalog/config.yaml
python scripts/pipeline.py prepare --config /data/study-a/configs/viral-catalog/config.yaml
# Add --execute only to create the selected Conda environments.
python scripts/pipeline.py run --config /data/study-a/configs/viral-catalog/config.yaml --profile profiles/local
```

`run` executes. A Slurm profile changes that execution into scheduler submissions. Use `plan` when only a preview is authorized. Inspect `python scripts/pipeline.py --help` and the relevant subcommand help in the installed version.

The native entrypoint is `workflow/Snakefile`; use the same explicit configuration and its declared run directory. Native dry-runs may inspect a development checkout. Real execution must use a release created by `python scripts/pipeline.py release --output /data/workflow-releases`; `pipeline.py run` freezes such a release automatically. The configuration must also be snapshotted; the snapshot command prints its immutable path. Use the frozen release for both commands and the same release-bound cluster-generic profile, if selected:

```bash
release=$(/path/to/controller/bin/python scripts/pipeline.py release --output /data/study-a/.workflow/releases)
snapshot=$(/path/to/controller/bin/python "$release/scripts/pipeline.py" snapshot --config /data/study-a/configs/viral-catalog/config.yaml)
/path/to/controller/bin/snakemake --snakefile "$release/workflow/Snakefile" --configfile "$snapshot" \
  --directory /data/study-a/runs/catalog-001 --profile /data/study-a/profiles/slurm-generic \
  --software-deployment-method conda --cores 16
```

First generate the profile for that exact release as described in [profiles](../../profiles/README.md). Choose the run directory from the configuration; this command executes and may submit jobs. The same module and identity checks apply through native Snakemake. Do not create dummy output files to bypass upstream work.

## Preflight checks, caches and how to force them

`check` (and `run`/`resume` before launching) verify the paired reads of enabled modules once: gzip stream integrity, equal R1/R2 record counts, read-name pairing at the start and end of both files (`/1`, `/2` and Illumina comments are ignored; swapped mates are reported), and the optional `read1_md5` / `read2_md5` columns of `samples.tsv`. Failures are coded `INT001`-`INT004` and name the sample, file and record index. `run`/`resume` also refuse `DSK001` when the filesystem of the run directory (jobs write to `RUN/work/tmp`) has less free space than `max(2 GiB, 2 x read input)`. Adjust the estimate per command with `VIROME_MIN_FREE_GB` and `VIROME_DISK_FACTOR`; the default only stops an obviously too-small disk. `status` adds a hint when a failed job's log shows `No space left on device`, `Errno 28` or `R_TempDir`.

Two caches live under `PROJECT/.workflow/` and are keyed by path, size, mtime and inode, so a large file is read once and again only when it changes: `intake/` (read check facts) and `hashes/` (input SHA-256 used for run identity; the identity still records content hashes). A file modified within the last 2 seconds is never cached. To force a full re-read, run the command with `VIROME_FORCE_REHASH=1` or delete those two directories. An in-place edit that preserves size, mtime and inode is not noticed by the caches.

## HPC layout

```text
software/workflow-releases/<release-id>/    fixed code used by jobs
shared/databases/<resource>/<version>/     prepared read-only references
shared/environments/                      prepared environment cache
projects/study-a/configs/                  editable project configurations
projects/study-a/runs/                     run results and execution state
projects/study-a/support/                  private diagnosis and patch records
```

These are roles, not mandatory absolute paths. The administrator's site policy determines where downloads may occur; indexing, decompression and scientific computation must use the approved compute mechanism. Never assume that an interactive login shell is a compute allocation.

Create and verify a new code release before submission. Every running and queued task must use that fixed release, including helper scripts. Uploading a patch to a different release does not stop an old job. Do not overwrite, rename or switch the path of code referenced by queued tasks.

The controller needs only its own bounded resources; each scientific rule declares its needs. Validate node visibility, environment creation and real logs with a small pilot before broad execution. A configured resource limit for one run does not cap another concurrent run.

## Completion

Check scheduler terminal state, Snakemake status, required products and content checks. A job ID, an existing file, a log saying 'started', or a successful dry-run does not establish completion. The report is a navigation aid; it does not turn predicted functions into experimental evidence.
