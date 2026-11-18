---
description: "How projects, configurations, runs and the commands fit together when running ViroStack locally or on Slurm."
---
# Running locally or on Slurm

Step-by-step guides live in the use skill: [first run on one machine](../../skills/virome-use/references/first-run-local.md)
and [Slurm and profiles](../../skills/virome-use/references/slurm-and-profiles.md). This page
explains how projects, runs and the commands fit together.

## Projects, configurations and runs

One code version serves many studies. A study can hold several analysis configurations, and each
configuration produces its own runs. What runs is decided only by the configuration you pass;
there is no current-project file or directory scan.

```text
study-a/
  samples.tsv
  configs/viral-catalog/config.yaml
  configs/annotation/config.yaml
  runs/catalog-001/
  runs/annotation-001/
  support/case-001/
```

Path resolution is described in [configuration](../../config/README.md#paths-and-composition);
the shell's current directory never changes it. The sample table carries explicit file paths;
filenames do not define treatments, time points, replicates or lane merging. Matching sample names
in different projects are fine; duplicates within one table are not.

Keep raw data outside run directories. Share immutable reference versions and prepared
environments, never writable run directories. A run can import completed products from another
run explicitly ([`extend`](recovery.md#adding-a-module-with-other-changes-extend)), with their
identity recorded.

Adding samples is a scientific choice: quantify them against the existing fixed catalog, or build a
new catalog. A new catalog changes the reference identity and can change membership,
representatives and abundance denominators.

A project configuration is an independent copy, not a live view of the repository template.
Upgrading can change module defaults for new runs (see the changelog); each run records the
effective values it used, and an earlier run keeps its effective configuration and code identity.
The project lock below keeps upgrades from reaching new runs until you accept them.

## Project layout and git

`init` writes `configs/NAME/config.yaml`, `samples.tsv`, `site.yaml`, `PLAN.md`, `.gitignore` and (from a
clean checkout) `virostack.lock`. For a folder that already holds data or earlier analyses, `pipeline.py
adopt --project DIR` writes whichever of these are missing and `ADOPT-REPORT.md`, which lists the read
files, sequence files and tables it found and the next steps (`intake scan` for reads, `contigs` and
`inputs` for existing assemblies and catalogs). It never moves, renames or deletes anything.

Recommended git convention for a project directory: commit `configs/`, `samples.tsv`, `PLAN.md`,
`site.yaml` and `virostack.lock` (the `.gitignore` written by `init` keeps reads, `runs/` and `.workflow/`
out); commit before each `run`, and tag that commit `run/RUN_NAME`, so the configuration of every run is
one `git show run/RUN_NAME` away; record accepted `upgrade`s in `PLAN.md`.

## Project lock

`PROJECT/virostack.lock` (JSON, meant to be committed with the project) names the frozen release
a project uses: its `release_id`, the `git_commit` it was frozen from, the Snakemake version, when it
was written and the `upgrades` accepted since. It holds no configuration: each attempt records
`effective-config.json`, and running the locked release reproduces its defaults.

- `init` writes the lock when the checkout is a clean git checkout, and the first `run` of a project
  without a lock that was never run or prepared before does the same; each prints one line. From a checkout with
  uncommitted changes under the release roots nothing is written (the line says why).
- `check`, `plan`, `snapshot`, `prepare`, `run`, `resume`, `add` and `extend` find the lock by walking
  up from `--config`. Started from a checkout, they hand the command to the locked release's own
  `scripts/pipeline.py` with the same arguments, so pulling new code changes nothing for the project.
  `status`, `methods` and `diagnose` read a run's records and are not handed over.
- If `PROJECT/.workflow/releases/ID` is missing (another machine, a cleaned `.workflow/`), it is
  rebuilt from `git archive` of the locked commit and must get the same id (`LCK003`, `LCK004`).
- A Snakemake version other than the lock's prints a warning.
- Started from another frozen release (`python RELEASE/scripts/pipeline.py resume ...`, the
  [IDN002](errors.md#idn002) recovery), that release runs, with a notice.
- A project that has runs but no lock keeps today's behaviour with a notice on `check`, `plan`,
  `run` and `extend`.

| Command | Does |
|---|---|
| `lock --config CONFIG` | Freezes this clean checkout into the project and writes the lock |
| `lock --from-run RUN [--commit SHA]` | Pins the release an earlier run used; `--commit` (checked by rebuilding) lets other machines rebuild it |
| `upgrade --config CONFIG` | Shows the effective-configuration difference between the locked release and this checkout, and the changed files grouped by module (a file that only moved is listed once, as moved) |
| `upgrade --config CONFIG --accept` | Moves the lock to this clean checkout's release and records the move under `upgrades` |

Accepting an upgrade is a method change for every later run of the project; note it in the project's
records. A flag added after the locked release is unknown to it; the error says so and names `upgrade`.

## The commands

| Command | Does |
|---|---|
| `check` | Validates the configuration, inputs and databases; prints missing databases with commands to get them |
| `plan` | Dry-run of the full computation in a temporary directory |
| `prepare [--execute]` | Lists, or with `--execute` creates, the selected rule Conda environments and smoke-tests each once |
| `run` | Freezes a code release and the configuration, then executes (with a Slurm profile: submits) |
| `add` | Runs newly enabled modules inside a finished run as a new attempt; nothing else may change |
| `status`, `resume`, `extend`, `diagnose` | See [recovery](recovery.md) |
| `lock`, `upgrade` | Pin a project to one release, and move it on; see [project lock](#project-lock) |

The smoke commands are in `workflow/envs/smoke.yaml`; results are recorded once per environment
content in `.workflow/environments/smoke.json`. A smoke test shows that each tool starts.
`python scripts/pipeline.py SUBCOMMAND --help` is authoritative for flags. `run` and `resume`
take one `--profile PATH` (Snakemake's `--workflow-profile` is not used) and pass `--cores` only
when you give it; other Snakemake options go into the profile ([profiles](../../profiles/README.md)).

## Native Snakemake

The native entrypoint is `workflow/Snakefile`, with the same explicit configuration and its declared
run directory. Dry-runs may use a development checkout; real execution uses a frozen release and a
configuration snapshot (`pipeline.py run` does both automatically):

```bash
release=$(/path/to/controller/bin/python scripts/pipeline.py release --output /data/study-a/.workflow/releases)
snapshot=$(/path/to/controller/bin/python "$release/scripts/pipeline.py" snapshot --config /data/study-a/configs/viral-catalog/config.yaml)
/path/to/controller/bin/snakemake --snakefile "$release/workflow/Snakefile" --configfile "$snapshot" \
  --directory /data/study-a/runs/catalog-001 --profile /data/study-a/profiles/slurm-generic \
  --software-deployment-method conda --cores 16
```

Generate the cluster-generic profile for that exact release first ([profiles](../../profiles/README.md)).
The same module and identity checks apply as through `pipeline.py`.

## Preflight checks and caches

`check` (and `run`/`resume` before launching) verify the paired reads of enabled modules once: gzip
stream integrity, equal R1/R2 record counts, read-name pairing in the first and last 1000 records
and in up to 1000 records spread over each file (every s-th record, s depending only on the record
count), mate markers in those sampled records (`/1` or `/2` after the name, else the Casava `1:N:` /
`2:N:` comment; read 1 must carry mate 1 and read 2 mate 2, so swapped, repeated or interleaved files
are reported; files without markers are compared by name only), and the optional `read1_md5` /
`read2_md5` columns of `samples.tsv`. Failures are `INT001`-`INT004` and name the sample, file and
record index.

`run`/`resume` refuse with `DSK001` when the run directory's filesystem (jobs write to
`RUN/work/tmp`) has less free space than `max(2 GiB, 2 x read input)`. Adjust per command with
`VIROME_MIN_FREE_GB` and `VIROME_DISK_FACTOR`. `status` adds a hint when a failed job's log shows
`No space left on device`, `Errno 28` or `R_TempDir`.

Two caches under `PROJECT/.workflow/` are keyed by path, size, mtime and inode, so a large file is
read again only when it changes: `intake/` (read checks) and `hashes/` (input SHA-256 for run
identity). Files modified within the last 2 seconds are never cached. An in-place edit that keeps
size, mtime and inode is not noticed; force a full re-read with `VIROME_FORCE_REHASH=1` or by
deleting those two directories.

## HPC layout

```text
software/workflow-releases/<release-id>/    fixed code used by jobs
shared/databases/<resource>/<version>/     prepared read-only references
shared/environments/                      prepared environment cache
projects/study-a/configs/                  editable project configurations
projects/study-a/runs/                     run results and execution state
projects/study-a/support/                  private diagnosis and patch records
```

These are roles, not required paths. Site policy decides where downloads happen; indexing,
decompression and computation belong on compute allocations, not the login shell. Every running and
queued job uses its fixed release, including helper scripts, so a patch goes into a new release and
never replaces code that queued jobs reference. The controller needs only modest resources; each
rule declares its own. A resource limit in one run's profile does not cap another concurrent run.

The run directory, the release and the databases must sit on a filesystem that the controller and
every compute node see at the same paths. Snakemake's remote storage plugins (S3, GCS, staging to
node-local disk) are not supported: several rules hand a results directory to their script, which
only works when that directory is the one the job writes to.

## Completion

A run is complete when the scheduler, Snakemake and `pipeline.py status` agree and the required
products exist. The report under `RUN/report/index.html` is for navigation; [results](results.md)
explains the states.
