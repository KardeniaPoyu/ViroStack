# Virome Workflow

A configurable Snakemake workflow for viral discovery, catalog construction, annotation, abundance and optional microbial genome analysis. Start with paired reads, assemblies, viral sequences or supported existing genome products. Select the analyses you need in a project configuration; disabled modules must not execute or require their databases.

## Quick start

Supported execution target: Linux x86_64, locally or on Slurm. Editing configs and `init`/`check`/`plan` also work elsewhere. You need the controller environment (Snakemake 9.23.1, see [environment specs](workflow/envs/README.md)) and this checkout; keep your project outside the checkout.

### For humans: paired reads to vOTU abundance

```bash
python scripts/pipeline.py init --project /data/study-a --recipe reads-to-votu-abundance
```

This writes `samples.tsv`, `configs/reads-to-votu-abundance/config.yaml`, a `databases.yaml` template and `NEXT-STEPS.md` in the project. Then, in order:

1. Fill `/data/study-a/samples.tsv` (columns `sample`, `read1`, `read2`; leave the others empty).
2. Prepare and register the five databases listed in `databases.yaml`, see [resource acquisition](docs/usage/resource-acquisition.md).
3. Check, preview, build environments, run:

```bash
python scripts/pipeline.py check --config /data/study-a/configs/reads-to-votu-abundance/config.yaml
python scripts/pipeline.py plan --config /data/study-a/configs/reads-to-votu-abundance/config.yaml
python scripts/pipeline.py prepare --config /data/study-a/configs/reads-to-votu-abundance/config.yaml --execute
python scripts/pipeline.py run --config /data/study-a/configs/reads-to-votu-abundance/config.yaml --cores 8
```

On Slurm, copy `profiles/slurm` into the project, set your account and partition, and add `--profile /data/study-a/profiles/slurm` to `plan` and `run` (see [profiles](profiles/README.md)).

The recipe runs all three viral detectors (VIBRANT, VirSorter2, DeepVirFinder; union). To drop DeepVirFinder change `deepvirfinder: true` to `false` in the config, right next to the tools block. Where the results are: [outputs guide](docs/usage/outputs.md).

### Ask your AI

Open your assistant in this checkout and paste one of these (change the paths). They grant analysis planning and configuration only; add what else you authorize (downloads, job submission).

> Read `skills/virome-use/SKILL.md`. I have paired reads listed in `/data/reads/manifest.csv`. Create a project in `/data/study-a` with the `reads-to-votu-abundance` recipe, fill `samples.tsv` from my manifest, tell me which databases are missing and how to get each one, then run `check` and `plan`. Do not download or submit anything yet.

> Read `skills/virome-use/SKILL.md`. I already have assemblies (`/data/study-a/assemblies/<sample>.fna`) and want viral discovery, quality and a vOTU catalog, no assembly step. Start from the recipe `reads-to-votu-abundance`, turn off qc and assembly, fill the `contigs` column, and keep abundance only if I also give reads. Run `check` and `plan`.

> Read `skills/virome-use/SKILL.md`. I already have a viral catalog FASTA at `/data/vir/catalog.fna` and the reads for my samples. Build a project that maps reads to this fixed catalog and produces abundance and diversity, with no detection or assembly. Run `check` and `plan`.

> Read `skills/virome-use/SKILL.md`. Take project `/data/study-a` (config `configs/reads-to-votu-abundance/config.yaml`) to Slurm on SSH alias `<cluster>`, workflow at `<workflow-path>`. Copy and adapt the Slurm profile with my account `<acct>` and partition `<part>`, check databases and environments, and show the plan. Ask me before submitting.

> Read `skills/virome-use/SKILL.md` and `docs/usage/recovery.md`. My run `/data/study-a/runs/run-001` failed. First run `python scripts/pipeline.py status --run /data/study-a/runs/run-001 --json`, explain what failed and which results are reusable, and propose the smallest safe recovery. Do not cancel jobs or delete results without asking.

> Read `skills/virome-use/SKILL.md`. Run `/data/study-a/runs/catalog-001` is finished and I now want annotation on top of its catalog. Use `python scripts/pipeline.py extend --from-run ... --dry-run` first and tell me what would be reused and what not; write the new configuration only after I agree.

If the assistant has no terminal access it should give you reviewable commands rather than claim it ran them. Adding a module to finished work is a new run that reuses verified products: `python scripts/pipeline.py extend --from-run OLD_RUN` ([recovery](docs/usage/recovery.md#adding-a-module-to-finished-work-extend)).

## Status

**Development candidate.** The repository contains migrated implementations and engineering tests. Clean Linux environment reconstruction, full reference preparation and real Slurm/scientific acceptance are separate release gates. See [implementation status](docs/development/implementation-status.md) and [validation](docs/development/validation.md). The workflow retains substantial scientific code and method defaults from its source baseline, with targeted compatibility and repair patches; this is not a claim that a rewrite is scientifically equivalent. The detailed source and patch ledger remains private until it can be reviewed for public release. The working title is not a final public brand. [License clearance](LICENSE) and citation ownership must be completed before public distribution.

## Start a project

The supported analysis target is Linux x86_64 CPU, locally or through Slurm. Editing configurations and running lightweight tests on another system does not establish bioinformatics tool support there.

Install Snakemake 9.23.1 and the required executor in a separate controller environment using [the environment specifications](workflow/envs/README.md). Keep code, user projects and shared databases separate. Use `python scripts/pipeline.py --help` for the installed version's command syntax.

```bash
# Run from this repository. Replace the project path with your own location.
python scripts/pipeline.py init --project /data/study-a
# Fill samples.tsv, select modules, and configure their resource locations first.
python scripts/pipeline.py check --config /data/study-a/configs/default/config.yaml
python scripts/pipeline.py plan --config /data/study-a/configs/default/config.yaml
```

Inspect the generated configuration and sample table before execution. [Configuration instructions](config/README.md) define path resolution, modules, tool parameters and external input requirements. The workflow does not infer treatments or biological replicates from filenames.

Prepare only resources required by the selected modules, then run using the [local or Slurm instructions](docs/usage/running.md). Native Snakemake remains available; the Python helper is not a second workflow scheduler.

For a reproducible, database-free paired-read QC setup and two resource-dependent configuration examples, see [synthetic examples](examples/README.md). A database-free [synthetic catalog smoke example](examples/catalog-smoke/README.md) exercises explicit candidates and clustering.

## Choose a useful starting point

| Starting material | Typical task | Additional requirement |
|---|---|---|
| Paired reads | QC, assembly and selected viral/MAG analyses | Environments and databases for selected modules |
| Assemblies | Viral discovery, quality and catalog construction | Sample-to-assembly mapping |
| Viral FASTA/catalog | Selected annotation or host prediction | Distinguish candidates from a dereplicated catalog |
| Viral catalog plus reads | Abundance against a fixed reference | Correct read/sample mapping |
| Existing MAGs | Quality, taxonomy, function or host-reference use | Genome identity and requested module inputs |

Optional modules include representative catalog quality, source-specific result summaries, AMG evidence, and MGE/KEGG functional summaries; see the [module guide](docs/modules/README.md) for their inputs and evidence boundaries.

Read-based abundance cannot be produced from sequence FASTA alone. Host predictions are computational evidence, and gene annotations do not establish expression or activity. See [module documentation](docs/modules/README.md).

## Work with an AI assistant

This project includes version-bound instructions for capable file/terminal agents. Automatic skill discovery is not assumed. Ask the agent to read the indicated file **in the same checkout it will use**:

> Read `skills/virome-use/SKILL.md` in this repository. My assemblies are in `/data/study-a/assemblies`. Create an analysis configuration for viral discovery, quality assessment and catalog construction under `/data/study-a/configs/viral-catalog`. Keep unrelated modules disabled. Validate the configuration and show the execution/resource plan.

> Read the use skill. On SSH alias `<cluster>`, the workflow is at `<workflow-path>` and my configuration is at `<project-path>/configs/viral-catalog/config.yaml`. Check the selected environments, databases and Slurm profile. Perform the preparation actions I have authorized and report the actual remaining prerequisites.

> Read `skills/virome-maintain/SKILL.md`. Investigate the failure in `<run-directory>`, create a private support case, reproduce the defect and make a focused patch. Explain which results remain reusable and verify the patch before preparing a new HPC release or an upstream contribution.

These prompts provide a goal and an execution boundary, not permission for unrelated downloads, cancellations, publication or data disclosure. If the assistant has no filesystem or SSH tools, it should prepare reviewable configuration/commands rather than claim execution.

## Find the right information

| Need | Source |
|---|---|
| Edit settings | [Configuration](config/README.md) and its module files |
| Install or attach references | [Database preparation](docs/usage/databases.md) |
| Run locally/on HPC | [Running](docs/usage/running.md) and [profiles](profiles/README.md) |
| Resume or repair a failed run | [Recovery](docs/usage/recovery.md); start with `python scripts/pipeline.py status --run RUN` |
| Find a specific output file | [Outputs guide](docs/usage/outputs.md) |
| Understand files, states and evidence | [Results](docs/usage/results.md) |
| Use multiple projects/configurations | [Project organization](docs/usage/projects.md) |
| Find scientific references | [References](docs/references/README.md) |
| Change code or contribute a fix | [Contributing](CONTRIBUTING.md) and the maintenance skill |

The repository does not contain research data, installed databases, environments or previous execution snapshots. Private support cases belong to the user project, not to the source repository. Ignore rules provide a safety net for common local directories and model files; they do not make it safe to place user data inside this checkout. Release creation scans its declared source directories directly and does not use `.gitignore` as an exclusion list, so keep projects, runs, support cases, models and databases outside those directories.
