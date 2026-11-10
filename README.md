# Virome Workflow

A configurable Snakemake workflow for viral discovery, catalog construction, annotation, abundance and optional microbial genome analysis. Start with paired reads, assemblies, viral sequences or supported existing genome products. Select the analyses you need in a project configuration; disabled modules never run and need no databases.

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

Development candidate: migrated from an internal study workflow, keeping its scientific code and method defaults with targeted repairs. Per-module verification is in [evidence](docs/development/evidence.md). The name is a working title; [license clearance](LICENSE) and citation ownership come before public distribution.

## Choose a starting point

| Starting material | Typical task | Additional requirement |
|---|---|---|
| Paired reads | QC, assembly and selected viral/MAG analyses | Environments and databases for selected modules |
| Assemblies | Viral discovery, quality and catalog construction | Sample-to-assembly mapping |
| Viral FASTA/catalog | Selected annotation or host prediction | Distinguish candidates from a dereplicated catalog |
| Viral catalog plus reads | Abundance against a fixed reference | Correct read/sample mapping |
| Existing MAGs | Quality, taxonomy, function or host-reference use | Genome identity and requested module inputs |

Without a recipe, `python scripts/pipeline.py init --project /data/study-a` writes a configuration with every module disabled; enable what you need and fill `samples.tsv` ([configuration](config/README.md)). Read-based abundance needs reads, not only sequences. Host predictions and gene annotations are computational evidence, not proof of infection or expression; the [module guide](docs/modules/README.md) describes each module's inputs and outputs. Database-free synthetic examples: [examples](examples/README.md) and the [catalog smoke example](examples/catalog-smoke/README.md).

## Find the right information

| Need | Source |
|---|---|
| Step-by-step help (for you or your AI) | [`skills/virome-use`](skills/virome-use/SKILL.md) |
| Edit settings | [Configuration](config/README.md) and its module files |
| Install or attach references | [Databases](docs/usage/databases.md) and [resource acquisition](docs/usage/resource-acquisition.md) |
| Run locally/on HPC | [Running](docs/usage/running.md) and [profiles](profiles/README.md) |
| Resume or repair a failed run | [Recovery](docs/usage/recovery.md); start with `python scripts/pipeline.py status --run RUN` |
| An error code | [Error codes](docs/usage/errors.md) |
| Find a specific output file | [Outputs guide](docs/usage/outputs.md) |
| Understand files, states and evidence | [Results](docs/usage/results.md) |
| Find scientific references | [References](docs/references/README.md) |
| Change code or contribute a fix | [Contributing](CONTRIBUTING.md) and [`skills/virome-maintain`](skills/virome-maintain/SKILL.md) |

To have an AI investigate and patch a failure: "Read `skills/virome-maintain/SKILL.md`. Investigate the failure in `<run-directory>`, create a private support case, reproduce the defect and make a focused patch."

The repository holds no research data, databases, environments or run snapshots. Keep projects, runs, support cases, models and databases outside the checkout: `release` copies its declared source directories as they are and does not consult `.gitignore`.
