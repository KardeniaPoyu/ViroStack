<h1 align="center">
  <img src="docs/assets/logo.svg" alt="ViroStack" width="460">
</h1>

<p align="center">
  <strong>A Snakemake workflow for virome and viral metagenomics analysis: from reads or assemblies to a vOTU catalog, vOTU abundance, phage host prediction and AMG annotation, with every run recorded and resumable.</strong>
</p>

<p align="center">
  <a href="https://snakemake.readthedocs.io/en/stable/"><img alt="Snakemake 9 (from 9.23.1)" src="https://img.shields.io/badge/snakemake-%E2%89%A59.23.1-039475?logo=snakemake&logoColor=white"></a>
  <a href="workflow/envs/README.md"><img alt="Deployment: conda" src="https://img.shields.io/badge/deploy-conda-3EB049?logo=anaconda&logoColor=white"></a>
  <a href="docs/usage/running.md"><img alt="Platform: Linux x86_64" src="https://img.shields.io/badge/platform-Linux%20x86__64-555555?logo=linux&logoColor=white"></a>
  <a href="profiles/README.md"><img alt="Executor: local or Slurm" src="https://img.shields.io/badge/executor-local%20%7C%20Slurm-1f6feb"></a>
  <a href="docs/modules/README.md"><img alt="35 modules" src="https://img.shields.io/badge/modules-35-7c3aed"></a>
  <a href="skills/virome-use/SKILL.md"><img alt="AI-assisted use and repair" src="https://img.shields.io/badge/AI--assisted-use%20%26%20repair-f4b740"></a>
  <a href="https://github.com/skitse/ViroStack/actions/workflows/ci.yml"><img alt="Tests" src="https://github.com/skitse/ViroStack/actions/workflows/ci.yml/badge.svg"></a>
  <a href="LICENSE"><img alt="License" src="https://img.shields.io/badge/license-MIT-blue"></a>
  <!--
    Add these once they exist (replace the DOI and journal):
    <a href="https://github.com/skitse/ViroStack/releases"><img alt="Release" src="https://img.shields.io/github/v/release/skitse/ViroStack"></a>
    <a href="https://doi.org/ZENODO_DOI"><img alt="DOI" src="https://zenodo.org/badge/DOI/ZENODO_DOI.svg"></a>
    <a href="https://doi.org/PAPER_DOI"><img alt="Cite the paper" src="https://img.shields.io/badge/cite-JOURNAL-orange"></a>
  -->
</p>

<p align="center">
  <a href="#quick-start">Quick start</a> ·
  <a href="#modules">Modules</a> ·
  <a href="#ask-your-ai">Ask your AI</a> ·
  <a href="#outputs">Outputs</a> ·
  <a href="#faq">FAQ</a> ·
  <a href="#documentation">Documentation</a> ·
  <a href="#citation">Citation</a>
</p>

ViroStack is a configurable Snakemake workflow for virome studies: viral metagenomics of phages and other viruses in shotgun metagenomes. It connects published tools to find viral contigs, check their quality, build a vOTU catalog, estimate vOTU abundance across samples, annotate viral genes and auxiliary metabolic genes (AMGs), and predict phage hosts, with an optional MAG track for the microbial side. Start with paired reads, assemblies, viral sequences or an existing vOTU catalog. Select the analyses you need in a project configuration; disabled modules never run and need no databases.

**What it does**

- **Reads to contigs:** fastp trimming, optional host-read removal, per-sample MEGAHIT assembly.
- **Viral discovery:** VIBRANT, VirSorter2 and DeepVirFinder; candidates are the union of the selected callers, with each tool's call kept.
- **vOTU catalog:** CheckV quality tiers, then BLAST and ANI clustering into dereplicated vOTU representatives with full membership.
- **vOTU abundance and diversity:** read mapping with recorded read filters and a coverage-breadth rule (CoverM `primary` by default: identity 90%, aligned 75%, breadth 75%; the samtools `breadth_filtered` policy beside it); counts, TPM, RPKM, alpha diversity, Bray-Curtis, PCoA.
- **Viral annotation and AMGs:** taxonomy, lifestyle and function from geNomad, PhaBOX, IMG/VR, eggNOG-mapper and DRAM-v, with AMG evidence.
- **Phage host prediction:** iPHoP and CRISPR spacer matches (CrisprOpenDB) reported side by side; vConTACT3 gene-sharing networks.
- **Microbial context (optional):** MAG binning, quality, dereplication and GTDB-Tk taxonomy; Kraken2, MetaPhlAn and HUMAnN read profiles.
- **Run records:** each run keeps the frozen code release, configuration, Conda environments and database receipts it used; `status` explains a run, `resume` continues it, `extend` builds on it.

**Who it is for:** researchers analysing viromes or the viral fraction of metagenomes on a Linux workstation or a Slurm cluster, who want to start from the data they already have and know which code, tools and databases produced each table. You can drive it yourself or through an AI coding assistant.

**Status:** development candidate (0.1.0-dev); per-module verification levels are recorded in [evidence](docs/development/evidence.md). Real-tool runs so far cover the read, detection, quality, catalog and abundance steps on synthetic or small reference input; annotation, host prediction and the MAG track have no real-tool run yet (levels in the [Modules](#modules) table).

## Highlights

- **Pick what you need.** 35 modules, each with its own parameter file and an `if CTX.enabled(...)` guard: switch on what you need, plug in the assemblies, viral catalog, MAGs or tool outputs you already have. Disabled modules never run and need no database.
- **Verification differs by module.** Real-tool runs so far cover the read, detection, quality, catalog and abundance steps on synthetic or small reference input; of the three callers only DeepVirFinder has run. Beyond that there is a DIAMOND resource-preparation run on a toy database and a vConTACT3 installation check; annotation, host prediction and the MAG track have no real-tool run yet.
- **Easy to start.** `init --recipe` writes a ready project; `check` names every missing database and how to get it; `plan` previews every job before anything runs.
- **Easy to steer.** `status` explains any run on one screen and prints the next safe command; every error carries a code, a `NEXT:` action and a documentation link.
- **Fits your cluster.** A workstation or Slurm from one profile; `--stage` splits a run to fit wall-time limits, and `resume` picks up after a killed controller without submitting a job twice.
- **Recorded runs.** Each run records the frozen code release, read-only databases with content receipts, and Conda environments package by package; `add` and `extend --from-run` build on finished work by reusing hash-verified results.
- **Safe updates.** A project lock keeps a project on one frozen release, so pulling new code changes nothing until you accept it. `upgrade` lists the modules a fix touches before you do; then `resume --adopt-release` brings it into an unfinished run when only modules without products changed, and `extend --from-run` starts a new run beside a finished one. Old and new code never mix in one result.
- **Evidence kept side by side.** Summaries keep each tool's call rather than one merged answer: the highest-confidence iPHoP host with every candidate and its score, host agreement compared at genus level with "no prediction" left out, IMG/VR identity and coverage over all alignment pieces of the best reference, and CrisprOpenDB as separate evidence.
- **Assistant-ready.** `skills install` gives Claude Code, Codex and other coding assistants the bundled skills; they open only the page a task needs.

<p align="center"><img src="docs/assets/lifecycle.svg" alt="Run lifecycle: init --recipe, check and plan, prepare and run, status, then resume or extend --from-run, with the safety checks at each stage" width="900"></p>

## Overview

<p align="center"><img src="docs/assets/overview.svg" alt="ViroStack workflow overview: reads and assembly, viral discovery, quality and vOTU catalog, abundance and diversity, annotation and AMG evidence, host prediction and gene sharing, MAG track, extensions, summaries and report, with the run-control commands" width="900"></p>

Numbered panels follow the data: reads are assembled per sample (1), three callers propose viral contigs (2), CheckV tiers and ANI clustering give the vOTU catalog (3), which feeds abundance (4), annotation (5) and host and gene-sharing analyses (6); MAGs (7) and the optional extensions (8) run beside it, and the summaries and HTML report (9) read whatever was enabled. Dashed boxes are optional modules or explicit external inputs.

## Modules

Every module is off unless your configuration enables it. Parameters live in [`config/modules/`](config/modules/); inputs, outputs and interpretation limits in the [module guide](docs/modules/README.md).

The last column is each module's verification level from [evidence](docs/development/evidence.md#verification-levels): L2 means synthetic tests of configuration and job graph only, L3 an installed and invoked tool, L4 a real-tool run on small synthetic or toy input. No module has reached L5 (representative complete runs) or L6 (scientific comparison). Modules at `<=L2` are implemented but have no real-tool run yet; do not treat them as production-supported.

<!-- module-levels:start (generated by scripts/module_levels.py; edit the evidence table) -->
| Stage | Modules | What it does | Key tools | Verification ([levels](docs/development/evidence.md#by-module)) |
|---|---|---|---|---|
| Reads | `qc`, `host_filter`, `assembly` | Trimming and filtering, host-read removal, per-sample assembly | fastp, BWA, MEGAHIT | L4 (synthetic) |
| Viral discovery | `viral_detection` | Viral candidates with per-tool evidence (union of selected callers) | VIBRANT, VirSorter2, DeepVirFinder (PyTorch) | L4 (synthetic, DeepVirFinder only) |
| Quality | `viral_quality`, `catalog_quality`, `contamination_flags` | CheckV evidence tiers per sample; separate assessment of representatives; likely-bacterial / plasmid-like vOTU flags (not a filter) | CheckV, geNomad scores, DRAM-v ribosomal proteins | L4 (real resource): `viral_quality`; <=L2: `catalog_quality`, `contamination_flags` |
| Catalog | `viral_catalog` | Dereplicated vOTU representatives with full membership and provenance | BLAST, ANI clustering | L3 (synthetic; L4 before the 2026-11-19 pair ANI change) |
| Abundance and diversity | `viral_abundance`, `viral_diversity` | Counts, TPM, RPKM, depth per abundance policy (default CoverM `primary`); alpha, Bray-Curtis, PCoA | BWA-MEM, CoverM, samtools | L3 (synthetic; L4 before the 2026-11-19 default change): `viral_abundance`; <=L2: `viral_diversity` |
| Viral annotation | `viral_annotation`, `amg_evidence` | Taxonomy, lifestyle, function and AMG evidence (with corrected DRAM-v flags) | geNomad, PhaBOX, IMG/VR, eggNOG-mapper, DRAM-v | <=L2 |
| Host prediction | `host_prediction`, `crispr_host_prediction` | Virus-host links from the default or a custom MAG-based database; public-spacer evidence | iPHoP (WiSH, RaFAH), GTDB-Tk, CrisprOpenDB | <=L2 |
| Gene sharing | `gene_sharing` | Gene-sharing networks and clusters against RefSeq prokaryotic viruses | vConTACT3 | L3 (installation) |
| MAGs | `mag_binning`, `mag_quality`, `mag_collection`, `mag_catalog`, `mag_abundance`, `mag_annotation` | Binning, quality, multi-run collection, dereplication, taxonomy, abundance, function | MetaBAT2, CONCOCT, MaxBin2, DAS Tool, CheckM2, GUNC, dRep, GTDB-Tk, CoverM, eggNOG, KOfam | <=L2: `mag_binning`, `mag_quality`, `mag_collection`, `mag_catalog`, `mag_annotation`; L4 (pilot data, two samples): `mag_abundance` |
| Functional panels | `functional_annotation`, `reference_annotation`, `functional_summary` | Protein panels, HMM profiles, resistance genes, reference viral databases, KEGG/MGE summaries | DIAMOND, HMMER, AMRFinderPlus, ResFinder, MMseqs2, PHROGs, envHOGDB, FAPROTAX | L4 (resource preparation, toy): `functional_annotation`; <=L2: `reference_annotation`, `functional_summary` |
| CRISPR, defense, microdiversity | `crispr`, `defense`, `microdiversity` | Spacer arrays and matches, defense and anti-defense systems, strain-level variation | MinCED, BLAST, DefenseFinder, Bowtie 2, inStrain | <=L2 |
| Community context | `microbial_profiles`, `euk_rrna` | Taxonomic and functional read profiles; eukaryotic rRNA extraction and 18S similarity | Kraken2, MetaPhlAn, HUMAnN, barrnap, SILVA | <=L2 |
| Comparison and trees | `reference_comparison`, `marker_tree`, `mag_virus_integration` | Catalog comparison with reference catalogs, marker phylogenies, virus-MAG integration tables | BLAST, MAFFT, IQ-TREE | <=L2: `reference_comparison`, `marker_tree`; L3 (Linux, synthetic tables): `mag_virus_integration` |
| Summaries and report | `sample_summary`, `result_summary`, `report` | Per-sample QC/assembly/detection tables, cross-tool evidence summaries, HTML report | Python | <=L2 |
<!-- module-levels:end -->

### Module details

<p align="center"><img src="docs/assets/viral-discovery.svg" alt="Viral discovery detail: three callers, union, CheckV tiers, BLAST and ANI clustering, CoverM primary and breadth_filtered abundance, diversity" width="900"></p>

<p align="center"><img src="docs/assets/annotation-host.svg" alt="Annotation and host detail: annotation tools, DRAM-v flag correction and AMG evidence, vConTACT3 gene sharing, host sources kept side by side" width="900"></p>

<p align="center"><img src="docs/assets/mag-track.svg" alt="MAG track detail: binning, DAS Tool, CheckM2 and GUNC, dRep, GTDB-Tk, CoverM abundance, function and virus-MAG integration" width="900"></p>

Thresholds shown are the defaults in [`config/modules/`](config/modules/); the figures are generated by [`docs/assets/src/make_figures.py`](docs/assets/src/make_figures.py).


## Quick start

Supported execution target: Linux x86_64, locally or on Slurm. Editing configs and `init`/`check`/`plan` also work elsewhere. You need the controller environment (Snakemake 9 from 9.23.1 on; 9.23.1 is the tested version, see [environment specs](workflow/envs/README.md)) and this checkout; keep your project outside the checkout.

### For humans: paired reads to vOTU abundance

```bash
python scripts/pipeline.py init --project /data/study-a --recipe reads-to-votu-abundance
python scripts/pipeline.py doctor --project /data/study-a
```

`init` writes `samples.tsv`, `configs/reads-to-votu-abundance/config.yaml`, a `databases.yaml` template, `NEXT-STEPS.md`, a site card (`site.yaml`) and an analysis plan (`PLAN.md`) in the project. `doctor` checks the machine and the site card and lists everything missing at once. Then, in order:

1. Fill `/data/study-a/samples.tsv` (columns `sample`, `read1`, `read2`; leave the others empty).
2. Prepare and register the five databases listed in `databases.yaml`, see the [database install guide](skills/virome-use/references/database-install-guide.md).
3. Check, preview, build environments, run:

```bash
python scripts/pipeline.py check --config /data/study-a/configs/reads-to-votu-abundance/config.yaml
python scripts/pipeline.py plan --config /data/study-a/configs/reads-to-votu-abundance/config.yaml
python scripts/pipeline.py prepare --config /data/study-a/configs/reads-to-votu-abundance/config.yaml --execute
python scripts/pipeline.py run --config /data/study-a/configs/reads-to-votu-abundance/config.yaml --cores 8
```

On Slurm, copy `profiles/slurm` into the project, set your account and partition, and add `--profile /data/study-a/profiles/slurm` to `plan` and `run` (see [profiles](profiles/README.md)).

Verification so far ([evidence](docs/development/evidence.md#workflow-wide-records)): the only recorded Slurm submissions went through `profiles/slurm-generic` (two synthetic QC pilots on one site); the full-workflow HPC test (run 86599) ran the local executor inside a Slurm allocation. `profiles/slurm`, which uses the official Slurm executor plugin, has no recorded run yet, so start a new site with a one- or two-sample pilot.

The recipe runs all three viral detectors (VIBRANT, VirSorter2, DeepVirFinder; union). To drop DeepVirFinder change `deepvirfinder: true` to `false` in the config, right next to the tools block. Where the results are: [outputs guide](docs/usage/outputs.md).

### Ask your AI

Install the skills once, so Claude Code, Codex and other assistants that read `~/.agents/skills` find them in any directory:

```bash
python scripts/pipeline.py skills install
```

Then open your assistant and paste one of these (change the paths). They grant analysis planning and configuration only; add what else you authorize (downloads, job submission).

> Read `skills/virome-use/SKILL.md`. I have paired reads listed in `/data/reads/manifest.csv`. Create a project in `/data/study-a` with the `reads-to-votu-abundance` recipe, fill `samples.tsv` from my manifest, tell me which databases are missing and how to get each one, then run `check` and `plan`. Do not download or submit anything yet.

> Read `skills/virome-use/SKILL.md`. I already have assemblies (`/data/study-a/assemblies/<sample>.fna`) and want viral discovery, quality and a vOTU catalog, no assembly step. Start from the recipe `reads-to-votu-abundance`, turn off qc and assembly, fill the `contigs` column, and keep abundance only if I also give reads. Run `check` and `plan`.

> Read `skills/virome-use/SKILL.md`. I already have a viral catalog FASTA at `/data/vir/catalog.fna` and the reads for my samples. Build a project that maps reads to this fixed catalog and produces abundance and diversity, with no detection or assembly. Run `check` and `plan`.

> Read `skills/virome-use/SKILL.md`. Take project `/data/study-a` (config `configs/reads-to-votu-abundance/config.yaml`) to Slurm on SSH alias `<cluster>`, workflow at `<workflow-path>`. Copy and adapt the Slurm profile with my account `<acct>` and partition `<part>`, check databases and environments, and show the plan. Ask me before submitting.

> Read `skills/virome-use/SKILL.md` and `docs/usage/recovery.md`. My run `/data/study-a/runs/run-001` failed. First run `python scripts/pipeline.py status --run /data/study-a/runs/run-001 --json`, explain what failed and which results are reusable, and propose the smallest safe recovery. Do not cancel jobs or delete results without asking.

> Read `skills/virome-use/SKILL.md`. Run `/data/study-a/runs/catalog-001` is finished and I now want annotation on top of its catalog. Use `python scripts/pipeline.py extend --from-run ... --dry-run` first and tell me what would be reused and what not; write the new configuration only after I agree.

If the assistant has no terminal access it should give you reviewable commands rather than claim it ran them. Adding a module to a finished run with nothing else changed: enable it and run `python scripts/pipeline.py add --config CONFIG` ([recovery](docs/usage/recovery.md#adding-modules-to-a-finished-run-add)). With other changes it is a new run that reuses verified products: `python scripts/pipeline.py extend --from-run OLD_RUN` ([recovery](docs/usage/recovery.md#adding-a-module-with-other-changes-extend)).

## Choose a starting point

| Starting material | Typical task | Additional requirement |
|---|---|---|
| Paired reads | QC, assembly and selected viral/MAG analyses | Environments and databases for selected modules |
| Assemblies | Viral discovery, quality and catalog construction | Sample-to-assembly mapping |
| Viral FASTA/catalog | Selected annotation or host prediction | Distinguish candidates from a dereplicated catalog |
| Viral catalog plus reads | Abundance against a fixed reference | Correct read/sample mapping |
| Existing MAGs | Quality, taxonomy, function or host-reference use | Genome identity and requested module inputs |

Already have a dereplicated vOTU catalog from another pipeline? `--recipe catalog-to-virome-ecology` starts there: set `inputs.viral_catalog` to the representatives FASTA and list paired reads in `samples.tsv`; it skips QC, assembly, detection and clustering and runs CheckV, annotation, hosts, gene sharing, AMG evidence, abundance and diversity on your catalog. The comments in the generated config show how to import existing abundance matrices instead of mapping reads, and how to turn on the MAG line.

Continuing a project another workflow started? `init --import-layout LAYOUT.yaml --from-run DIR --from-stage NAME` uses the products of its finished stages in place and runs only what comes after; a small layout file describes where that workflow writes them ([import layouts](docs/usage/import-layouts.md)). `--recipe` also takes the path to a recipe file of your own.

Without a recipe, `python scripts/pipeline.py init --project /data/study-a` writes a configuration with every module disabled; enable what you need and fill `samples.tsv` ([configuration](config/README.md)). Read-based abundance needs reads, not only sequences. Host predictions and gene annotations are computational evidence, not proof of infection or expression; the [module guide](docs/modules/README.md) describes each module's inputs and outputs. Database-free synthetic examples: [examples](examples/README.md) and the [catalog smoke example](examples/catalog-smoke/README.md).

## Outputs

Each run directory holds `results/<module>/` (with a `status.json` per module), `provenance/` and `report/index.html`. The files most studies start from:

| Result | File (relative to the run directory) |
|---|---|
| vOTU representatives and membership | `results/viral_catalog/representatives.fna`, `membership.tsv`, `members.tsv` |
| Per-sample candidates and quality tiers | `results/viral_detection/<sample>/candidates.fna`, `results/viral_quality/<sample>/quality_summary.tsv` |
| vOTU abundance matrices (the run's default policy, CoverM `primary` unless configured otherwise; each policy also in its own folder, `coverm_primary/`, `breadth_filtered/`) | `results/viral_abundance/votu_tpm.tsv`, `votu_counts_breadth_filtered.tsv`, `votu_rpkm.tsv` (`status.json` there names the policy) |
| Diversity | `results/viral_diversity/alpha.tsv`, `bray_curtis.tsv`, `pcoa_scores.tsv` |
| HTML overview of the run | `report/index.html` |

Every product, module by module: [outputs guide](docs/usage/outputs.md). File states and evidence semantics: [results](docs/usage/results.md).

## FAQ

### Can I start from assemblies or an existing viral catalog?

Yes. Fill the `contigs` column of `samples.tsv` and turn off `qc` and `assembly` to start from assemblies, or use `viral_candidates` for viral sequences you already called. For a dereplicated vOTU catalog from another pipeline, `init --recipe catalog-to-virome-ecology` skips QC, assembly, detection and clustering and starts from the catalog FASTA and the reads. Existing MAGs can be supplied too; see [Choose a starting point](#choose-a-starting-point) and [configuration](config/README.md).

### Which databases do I need?

Only those of the modules you enable. The `reads-to-votu-abundance` recipe needs five (VIBRANT databases and models, VirSorter2, DeepVirFinder models, CheckV), and `python scripts/pipeline.py check --config CONFIG` names every missing one with how to get it. DeepVirFinder's models are for academic or non-commercial use only; turn the caller off if that does not fit. Guides: [database install guide](skills/virome-use/references/database-install-guide.md), [databases](docs/usage/databases.md), [resource acquisition](docs/usage/resource-acquisition.md).

### Does it run on Slurm?

Yes, through the Slurm executor plugin (`profiles/slurm`) or a cluster-generic profile, and `--stage` splits a run to fit wall-time limits. Recorded Slurm submissions so far are two synthetic QC pilots through `profiles/slurm-generic`; `profiles/slurm` has no recorded run yet, so start a new site with a small pilot. See [running](docs/usage/running.md) and [profiles](profiles/README.md).

### How verified is each module?

Each module has a level in [evidence](docs/development/evidence.md), repeated in the [Modules](#modules) table. The highest reached is L4: a real tool run on small synthetic or toy input. No module has a representative complete run (L5) or a scientific comparison (L6), and modules at `<=L2` have no real-tool run at all. A run on a public mock phage community, with expected results recorded before any run, is [prepared](examples/mock15/README.md) but not yet run.

### Can an AI assistant operate it?

It is set up for that, but how well a given model does has not been measured. The repository ships [AGENTS.md](AGENTS.md) and two skills ([use](skills/virome-use/SKILL.md), [maintain](skills/virome-maintain/SKILL.md)) that `python scripts/pipeline.py skills install` makes available to Claude Code, Codex and other assistants. The tools print a `NEXT:` step for every error and `SUGGEST:` lines in `status`, `check` and `plan`, and `status --json` follows a [versioned schema](docs/usage/status-schema.md). An [agent task suite](docs/development/agent-tasks.md) is written; in a first trial two Claude models passed 9 of 12 task runs, which led to one change in `status`. The acceptance run with the target model has not been done.

### Which tools, versions and databases produced my results?

Each run records them. `python scripts/pipeline.py methods --run RUN` writes a methods draft with software versions and citations; `audit` runs read-only checks over the product tables, `export` writes a submission package and `crate` writes RO-Crate metadata. Limits: `audit`, `export` and `crate` are tested on hand-made records only, there are no deposit tables yet, and the RO-Crate output passes the required checks of the official validator on a test record only (no real run yet). See [outputs](docs/usage/outputs.md).

### Can I add an analysis to a finished run?

Yes. With nothing else changed, enable the module and run `python scripts/pipeline.py add --config CONFIG`; with other changes, `extend --from-run OLD_RUN` starts a new run that reuses the products whose code, environments and databases are unchanged, checked against stored hashes. See [recovery](docs/usage/recovery.md).

### How is ViroStack different from VirMake, ViWrap, What the Phage or Hecatomb?

Their scopes overlap with ViroStack's, and several are the better choice for some studies. The table summarises what our [prior-art survey](docs/development/roadmap/prior-art.md#4-virome-pipelines) of 2026-11-16 read in each tool's README, paper or documentation (some only in part). It records what those documents say, not what the tools cannot do, and the tools change often; check their current pages.

| Pipeline (engine) | Starts from | Paper or release | Suits best when |
|---|---|---|---|
| [VirMake](https://github.com/Rounge-lab/VirMake) (Snakemake) | Paired reads or contigs | bioRxiv preprint 2025; v1.1.0 released 2026-11-13 | You want a Snakemake workflow of similar scope (VirSorter2 or geNomad, CheckV, vOTUs, taxonomy, annotation, Bowtie2 abundance) with a preprint and recent releases. |
| [ViWrap](https://github.com/AnantharamanLab/ViWrap) (Python wrapper) | A metagenome assembly (reads optional) | iMeta 2023 | You have assemblies and want identification with three tools, viral genome binning with vRhyme, taxonomy and host prediction from one command. ViroStack has no viral binning step. |
| [What the Phage](https://github.com/replikation/What_the_Phage) (Nextflow) | Contigs | GigaScience 2022 | You want phages identified by a consensus of many tools (16), with a per-sample HTML report and versioned containers. ViroStack runs up to three callers. |
| [Hecatomb](https://github.com/shandley/hecatomb) (Snakemake) | Reads | GigaScience 2024 | You want read-level viral profiling, with false-positive viral annotations removed by tiered database searches. ViroStack's viral analyses work on contigs and vOTUs. |
| [ViroProfiler](https://github.com/deng-lab/viroprofiler) (Nextflow, nf-core based) | Reads | Gut Microbes 2023 | You prefer containers and Nextflow, with five identification tools, DRAM-v, iPHoP and BACPHLIP lifestyle prediction. Last release 2023-05. |
| [VIRify](https://github.com/EBI-Metagenomics/emg-viral-pipeline) (Nextflow) | Contigs | bioRxiv 2022 | You want EBI MGnify's viral contig detection, annotation and taxonomy, with a GFF summary. |
| [nf-core/phageannotator](https://nf-co.re/phageannotator/) (Nextflow) | nf-core/mag assemblies | Page says development version | You already run nf-core/mag and want geNomad, CheckV, vRhyme, abundance, host and lifestyle prediction on top. |
| [nf-core/viralmetagenome](https://nf-co.re/viralmetagenome/) (Nextflow) | Reads of single-virus samples | Release 1.2.0 | A different task: whole-genome reconstruction and iSNV detection for one virus (epidemiology), not community viromes. |
| ViroStack (Snakemake) | Reads, assemblies, viral sequences, a vOTU catalog or MAGs | Not yet; paper in preparation | You want to start from what you already have, keep each tool's call side by side, and build on finished runs. Of the pipelines we reviewed, none documents reusing checked products of an earlier run, which `extend --from-run` and `add` do. No module is above L4. |

Of the pipelines we reviewed, VirMake, ViWrap, What the Phage, Hecatomb and ViroProfiler each have a paper or preprint, which ViroStack does not have yet. Projects that pair Snakemake with agent skills or MCP servers also exist (section 6 of the survey).

### How do I cite it?

The paper is not published yet; the [Citation](#citation) section and [CITATION.cff](CITATION.cff) will carry it. Please also cite the tools and databases your run used: `python scripts/pipeline.py methods --run RUN` lists them with versions, and the [references](docs/references/README.md) page has BibTeX records.

## Documentation

| Need | Source |
|---|---|
| Step-by-step help (for you or your AI) | [`skills/virome-use`](skills/virome-use/SKILL.md) |
| Getting started in Chinese (中文上手指南) | [Quick start (zh)](docs/usage/quickstart.zh.md) |
| Edit settings | [Configuration](config/README.md) and its module files |
| What each module does | [Module guide](docs/modules/README.md) |
| Install or attach references | [Databases](docs/usage/databases.md) and [resource acquisition](docs/usage/resource-acquisition.md) |
| Run locally/on HPC | [Running](docs/usage/running.md) and [profiles](profiles/README.md) |
| Resume or repair a failed run | [Recovery](docs/usage/recovery.md); start with `python scripts/pipeline.py status --run RUN` |
| An error code | [Error codes](docs/usage/errors.md) |
| Find a specific output file | [Outputs guide](docs/usage/outputs.md) |
| Understand files, states and evidence | [Results](docs/usage/results.md) |
| How far each module is verified | [Evidence](docs/development/evidence.md) |
| Architecture and module responsibilities | [Architecture](docs/development/architecture.md) and [module map](docs/development/module-map.md) |
| Find scientific references | [References](docs/references/README.md) |
| Change code or contribute a fix | [Contributing](CONTRIBUTING.md) and [`skills/virome-maintain`](skills/virome-maintain/SKILL.md) |
| Release history | [Changelog](CHANGELOG.md) |

To have an AI investigate and patch a failure: "Read `skills/virome-maintain/SKILL.md`. Investigate the failure in `<run-directory>`, create a private support case, reproduce the defect and make a focused patch."

The repository holds no research data, databases, environments or run snapshots. Keep projects, runs, support cases, models and databases outside the checkout: `release` copies its declared source directories as they are and does not consult `.gitignore`.

## Citation

If you use ViroStack, please cite:

> **PAPER_TITLE.**
> AUTHORS. _JOURNAL_ YEAR. doi: [PAPER_DOI](https://doi.org/PAPER_DOI)

Software archive: [ZENODO_DOI](https://doi.org/ZENODO_DOI). Machine-readable metadata: [CITATION.cff](CITATION.cff).

ViroStack orchestrates published tools and databases. Please also cite the tools and resources your run actually used: the exact versions are recorded in the run's provenance, and the [references](docs/references/README.md) page lists primary sources with [BibTeX records](docs/references/references.bib).

## Developed by

ViroStack is developed and maintained by **Shiqing Wang** and the **Boa Yang Lab** at **Minzu University of China**.

<!-- Optional: lab logo at docs/assets/lab-logo.svg, contributor list, funding acknowledgements (FUNDER, GRANT_ID). -->

Contributions are welcome: see [Contributing](CONTRIBUTING.md).

## License

MIT. See [LICENSE](LICENSE) and [THIRD_PARTY_NOTICES](THIRD_PARTY_NOTICES.md). Third-party programs, databases and model weights keep their own licenses and access conditions.

## Contact

Questions and bug reports: [GitHub issues](https://github.com/skitse/ViroStack/issues). Scientific correspondence: Shiqing Wang (sonnet@muc.edu.cn).
