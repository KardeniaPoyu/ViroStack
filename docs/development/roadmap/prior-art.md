# Prior-art survey

Status: survey of 2026-11-16 (work package F3). It supports the README wording and the software description
in the research paper; it is not a literature review and not a commitment. Companion pages: [roadmap](README.md),
[work plan](work-plan.md), [design notes](design-notes.md).

## How this survey was done, and what it cannot show

Every entry below was fetched and read on 2026-11-16 as the pages stood on that day (documentation pages,
READMEs, release lists from the GitHub API, and open-access paper text or abstracts). Nothing was taken from
search-result snippets alone; where a claim comes from a snippet or from the roadmap's earlier notes and was
not re-read, it is marked **unconfirmed**. The last section lists each source with how much of it was read.

Limits that matter for wording:

- **Absence is not shown.** "I found no virome pipeline that does X" means "none of the documents listed here
  describes X". Documentation pages of VirMake, Hecatomb and ViWrap were read only in part (see the source
  register), and the survey is small: about thirty sources, no systematic database search (PubMed, bioRxiv,
  GitHub topic crawl).
- **The field moves fast.** Several tools below changed within the last month (VirMake v1.1.0 on
  2026-11-13, a Snakemake RO-Crate reporter on 2026-11-05, WtP v2.0.0 on 2026-10-06). Re-run the checks in
  [Before release](#before-release) when the README wording is finalised.
- **Statements about ViroStack** come from the repository's own documents (README, CHANGELOG, design notes).
  How far each is verified is recorded in [evidence](../evidence.md), which this survey did not re-check.

Each entry has the same three parts: *What it is* (with date), *Source* and *For our wording*.

## 1. Project and version pinning

### 1.1 Snakedeploy `deploy-workflow`

*What it is.* A command-line tool and Python library from the Snakemake project. `deploy-workflow` writes a
small `workflow/Snakefile` in the user's project that declares an upstream workflow as a Snakemake module,
pinned with exactly one of `--tag`, `--branch` or `--commit`; it also copies the upstream `config/` and
`profiles/` directories as templates. The page advises putting the deployed project in its own git
repository. Snakedeploy also has `pin-conda-envs` (writes per-platform `*.pin.txt` files that Snakemake uses to
install exactly pinned packages) and tools to update environment files and wrapper versions. Latest release
read: v0.18.1, 2026-10-28.

*Source.* [Deploy workflows](https://snakedeploy.readthedocs.io/en/latest/workflow_users/workflow_deployment.html);
[Snakedeploy overview](https://snakedeploy.readthedocs.io/en/latest/);
[Snakemake: Distribution and Reproducibility](https://snakemake.readthedocs.io/en/stable/snakefiles/deployment.html)
(page header: Snakemake 9.27.2); [release list](https://github.com/snakemake/snakedeploy/releases).

*For our wording.* Pinning an upstream workflow to a tag or commit inside a user project is established
Snakemake practice, and so are pinned conda environments. ViroStack must not describe "version pinning of a
workflow" or "pinned environments" as a contribution. What the pages do not describe (and the survey did not
find elsewhere) is a project-level lock that also binds configuration, databases and the run's own frozen
code release; that is the planned project lock ([design notes §2](design-notes.md#2-project-lock-and-dispatch))
and may be described only once it exists and is tested, and then as "ViroStack records X, Y and Z", not as
"unlike Snakedeploy".

### 1.2 Snakemake workflow catalog and its standards

*What it is.* A catalog that harvests public GitHub repositories containing Snakemake workflows. A repository
is listed as a "standardized usage" workflow if it has `workflow/Snakefile`, configuration instructions in
`config/README.md`, and a `.snakemake-workflow-catalog.yml` file; plain inclusion needs only a README that
mentions snakemake and workflow, and a `Snakefile` or `workflow/Snakefile`. Its stated aims are
reproducibility, scalability and modularity.

*Source.* [The catalog](https://snakemake.github.io/snakemake-workflow-catalog/docs/catalog.html),
[catalog home](https://snakemake.github.io/snakemake-workflow-catalog/).

*For our wording.* The repository already follows the `workflow/Snakefile` and `config/README.md` layout.
Whether ViroStack is listed, or has `.snakemake-workflow-catalog.yml`, was not checked. "Follows the Snakemake
workflow layout conventions" is safe; "catalog-listed" is not until verified.

### 1.3 nf-core versioning and release rules

*What it is.* nf-core pipelines must use stable, numeric semantic-version tags (no `v` prefix), GitHub
releases and a changelog; the guideline defines which changes are major (renamed parameters, changed output
formats, dependency upgrades that change outputs), minor and patch. nf-core/tools is the tooling around it
(latest release read: 4.2.2, 2026-11-11). Nextflow users pin a pipeline with `-r`; the What the Phage README
shows `nextflow run replikation/What_the_Phage -r v2.0` for a stable run.

*Source.* [Semantic versioning](https://nf-co.re/docs/guidelines/pipelines/requirements/semantic_versioning);
[nf-core/tools releases](https://github.com/nf-core/tools/releases);
[What the Phage README](https://github.com/replikation/What_the_Phage).

*For our wording.* The rule that a change in tool, parameter or output format is a release-level event is the
same idea as our requirement to report method changes in the changelog separately from refactoring. It is
common practice, not ours. nf-core's rule is about pipeline releases; it says nothing about a user's project
or run identity (the guideline page does not discuss it).

## 2. Module templates and conformance checks

### 2.1 nf-core pipeline template, sync and `nf-core pipelines lint`

*What it is.* Every nf-core pipeline must be created from the nf-core template with `nf-core pipelines create`;
this creates the git structure that lets the automated *sync* open pull requests with template updates on a
special `TEMPLATE` branch each time nf-core/tools is released. `nf-core pipelines lint` checks a pipeline
against the community guidelines, can be restricted to named tests, can fix some findings with `--fix`
(requires a clean git tree), and its tests can be switched off in `.nf-core.yml`. The guideline says
the pipeline must have no lint failures, run in CI before release.

*Source.* [Use the template](https://nf-co.re/docs/guidelines/pipelines/requirements/use_the_template),
[Pass lint tests](https://nf-co.re/docs/guidelines/pipelines/requirements/linting),
[Linting a workflow](https://nf-co.re/docs/nf-core-tools/cli/pipelines/lint),
[Pipeline sync](https://nf-co.re/docs/nf-core-tools/cli/pipelines/sync).

*For our wording.* A scaffold plus a conformance check plus template updates is nf-core's established
pattern, in the Nextflow ecosystem. A ViroStack module template and conformance check
([design notes §5](design-notes.md#5-module-layout)) is a Snakemake-side analogue. Say "analogous to nf-core's
template and lint", not "new". Whether a comparable Snakemake-side tool exists beyond `snakemake --lint` was
not surveyed (unconfirmed).

### 2.2 nf-core module specification and `nf-core modules lint`

*What it is.* A written specification for reusable modules (one tool or subtool per module, all file inputs
as channels, optional tool arguments through `task.ext.args`, and so on) and a linter for modules, which also
checks `meta.yml` and can add ontology and bio.tools identifiers with `--fix`.

*Source.* [Module specification, general](https://nf-co.re/docs/specifications/components/modules/general),
[Lint a module](https://nf-co.re/docs/nf-core-tools/cli/modules/lint).

*For our wording.* Per-module specification and lint exist in nf-core at a finer grain (one tool per module)
than ViroStack's planned module directories (workflow, environments, database recipes, tests, skill fragment,
claims). The agent-skill fragment and the claims file per module were not found in the nf-core pages read.
That difference may be described factually; it is not evidence of novelty.

### 2.3 Snakemake's own module system

*What it is.* Snakemake can import rules from another workflow with `module ... use rule ...`, from a local
path or a GitHub tag or commit. Snakedeploy writes exactly that. ViroStack's decision D7 (new modules added
with `include`) is a separate, simpler mechanism.

*Source.* [Snakemake: Modularization](https://snakemake.readthedocs.io/en/stable/snakefiles/modularization.html).

*For our wording.* Do not call ViroStack's module layout "a new module system".

## 3. Run provenance export

### 3.1 Workflow Run RO-Crate (the profiles and the paper)

*What it is.* A profile collection on top of RO-Crate and Schema.org for recording the execution of a
computational workflow at three levels: Process Run Crate, Workflow Run Crate and Provenance Run Crate
(the last records individual tool executions). Citation: Leo S, Crusoe MR, Rodríguez-Navas L, et al. (2024),
*Recording provenance of workflow runs with RO-Crate*, PLoS ONE 19(9): e0309210,
[doi:10.1371/journal.pone.0309210](https://doi.org/10.1371/journal.pone.0309210) (arXiv 2312.07852, first
posted 2023-12-13). The community page lists implementations: runcrate, Galaxy (23.1.1 or later, Workflow
profile), COMPSs, StreamFlow, WfExS, Sapporo, Autosubmit, Nextflow (nf-prov 1.4.0 or later, Provenance),
Snakemake (`snakemake-report-plugin-rocrate`, Provenance) and a FAIR Data Registry (Process); it also lists a
validator (`roc-validator`) and an agentic skill for making Process Run Crates.

*Source.* [Workflow Run RO-Crate](https://w3id.org/ro/wfrun);
[arXiv abstract](https://arxiv.org/abs/2312.07852).

*For our wording.* An RO-Crate describing a run is a community standard with several implementations. The
roadmap's "submission-ready export: RO-Crate run package" is therefore a standards-based feature, and may be
described as "exports a Workflow Run RO-Crate" only after the output validates against the profile
(`roc-validator`) and says which profile level it implements.

### 3.2 `snakemake-report-plugin-rocrate`

*What it is.* A Snakemake report plugin (`snakemake --reporter rocrate`, Snakemake 8.5 or later) that writes a
Provenance Run Crate 0.5 (RO-Crate 1.1, Workflow RO-Crate 1.0) after a run, as a ZIP or as
`ro-crate-metadata.json` next to the outputs, and validates it with `roc-validator`. Per its README it records
the rules that ran, input and output files, and, for jobs with a materialised conda environment, the installed
package names and versions read from `conda-meta` (including unpinned and transitive packages; packages
installed only with pip are not listed). It does not invent metadata Snakemake lacks, such as workflow
authorship or a released workflow version. Repository created 2026-04-09, first release v0.1.0 on
2026-11-05, MIT licence, the README says it is under active development; 3 stars on the day of reading.

*Source.* [README](https://github.com/snakemake/snakemake-report-plugin-rocrate),
[plugin catalog page](https://snakemake.github.io/snakemake-plugin-catalog/plugins/report/rocrate.html),
[repository metadata and release list](https://api.github.com/repos/snakemake/snakemake-report-plugin-rocrate).

*For our wording.* This **contradicts the roadmap's earlier note** ([design notes §7](design-notes.md#7-ro-crate-export):
"existing reporter plugins (for example `wrroc`) exist, but ... maintenance status was not confirmed", and
Snakemake's own metadata lacks tool versions). The plugin that exists is named `rocrate`, had its first release
11 days before this survey, and does read installed package versions. Consequences: (a) do not write that Snakemake has no
RO-Crate reporter; (b) the decision to write our own exporter should be taken again with this in view (use the
plugin and add ViroStack-specific records, or write our own mapping); (c) what ViroStack adds is only what the
README does not mention: database receipts, the reuse record, the frozen release identity. Whether the plugin
records these was not tested here (unconfirmed). PyPI could not be read (JavaScript challenge), so
distribution status is unconfirmed.

### 3.3 Earlier Snakemake route: the `wrroc` scaffold of UoM Research IT

*What it is.* A repository by the University of Manchester Research IT team that documents how to scaffold a
Snakemake report plugin named `snakemake-report-plugin-wrroc` and notes problems in the plugin template. It is
a how-to, not a released reporter; the README says nothing about maintenance.

*Source.* [ro-crate_snakemake_tooling README](https://github.com/UoMResearchIT/ro-crate_snakemake_tooling).

*For our wording.* The `wrroc` name in our design notes comes from here. Nothing in it supports "Snakemake has
an exporter". A statement in a search result that a hackathon found tool versions missing from Snakemake's
metadata was **not re-read at its source** and must not be quoted.

### 3.4 Nextflow `nf-prov`

*What it is.* A Nextflow plugin that renders provenance reports in BioCompute Object, Workflow Run RO-Crate
(since 1.4.0, 2025-02-06, "all three profiles"), a task-graph and GEXF format. Latest release read: 1.8.0,
2026-10-13 (needs Nextflow 26.10); Apache-2.0. nf-core's guideline says an nf-core pipeline must ship its own
RO-Crate describing the pipeline, and that for run provenance one should use nf-prov (the page calls it
in development).

*Source.* [nf-prov README](https://github.com/nextflow-io/nf-prov),
[nf-prov at researchobject.org](https://www.researchobject.org/ro-crate/nf-prov),
[nf-core RO-Crate requirement](https://nf-co.re/docs/guidelines/pipelines/requirements/ro_crate.html),
[releases](https://github.com/nextflow-io/nf-prov/releases).

*For our wording.* Run-level RO-Crate export from a workflow engine plugin is available in Nextflow since
early 2025 and is required thinking in nf-core. It reinforces 3.1: standards-based, not novel.

### 3.5 Galaxy

*What it is.* Galaxy can export a workflow invocation as a Workflow Run RO-Crate (a Galaxy Training Network
tutorial, last modified 2026-09-21; Galaxy 23.1.1 or later per the WRROC page). It needs Celery tasks enabled
on a local instance.

*Source.* [GTN: Exporting Workflow Run RO-Crates from Galaxy](https://training.galaxyproject.org/training-material/topics/fair/tutorials/ro-crate-in-galaxy/tutorial.html).

*For our wording.* Same as 3.4.

## 4. Virome pipelines

Columns: *Scope* is what the README or paper says it does. *Versions* means whether the sources I read say that
tool versions or the code release are recorded with a result. *Reuse* means reuse of finished products
from an earlier run. *Audit* means checks that qualify the biological conclusion (for example contamination or
host-read checks), not input validation or quality filtering of sequences. "Not found" means not found in the
documents read.

| Tool (engine) | Scope | Versions | Reuse | Audit |
|---|---|---|---|---|
| **VirMake** (Snakemake), v1.1.0 2026-11-13; bioRxiv 2025 | Paired-end reads or contigs: fastp, metaSPAdes, VirSorter2 or geNomad, CheckV, vOTUs (Galah), taxonomy, annotation, Bowtie2 abundance; sample and vOTU summary tables | Not found | Not found; modules can run on pre-assembled input | CheckV quality filter only |
| **ViWrap** (Python wrapper), v1.3.1 2024-10-25; iMeta 2023 | Needs a prior metagenome assembly (reads optional): identify with VIBRANT, VirSorter2, DeepVirFinder, bin with vRhyme, taxonomy, host prediction | Run log records the command and step times; version recording not found | Not found | Not found |
| **What the Phage** (Nextflow), v2.0.0 2026-10-06; GigaScience 2022 | Contigs only: 16 identification tools combined into a consensus, CheckV quality, annotation, taxonomy, host, lifecycle, HTML report per sample | Containers tagged by tool version (paper); raw tool outputs kept | Databases cached between runs; no result reuse found | Consensus of tools |
| **Hecatomb** (Snakemake, Snaketool command line), v1.3.4 2025-09-16; GigaScience 2024 | Reads: preprocessing, read-level and contig annotation with tiered database searches, abundance | Not found | Options to skip assembly or cross-assemble; not result reuse | Removes false-positive viral annotations by tiered searches and QC; read-level |
| **ViroProfiler** (Nextflow, nf-core based), v0.2.5 2023-05-25; Gut Microbes 2023 | Reads: assembly, binning, five identification tools, CheckV, taxonomy, DRAM-v, iPHoP, BACPHLIP | Containerised; versions not found | Optional steps skipped by the user | Not found. Last release is 2023; maintenance unconfirmed |
| **VIRify** (Nextflow, EBI MGnify) | Detection, annotation, taxonomic classification of viral contigs; CheckV; GFF summary; bioRxiv 2022 | Not found | Not found | Not found |
| **nf-core/phageannotator** (Nextflow) | geNomad, CheckV, vRhyme, abundance, host and lifestyle prediction, from nf-core/mag assemblies; page says development version; release status unconfirmed | Not found | Not found | Not found |
| **nf-core/viralmetagenome** (Nextflow), 1.2.0 | Whole-genome reconstruction with iSNV detection for single-virus samples (epidemiology); a different scope from community virome analysis | Not found | Not found | Not found |
| **CSCCD-MetagenomeFlow** (scripts plus Snakemake plus MCP), created 2026-09-23, MIT | Gut bacteria, viruses and fungi in parallel, raw reads to statistics; agent skill cards, MCP servers, step validator (PASS/FAIL), evidence sidecars, production write guard, per-database provenance manifests, conda lockfiles | Per-environment lockfiles and database manifests (README) | Not found | Per-step output validator; evidence sidecars (host evidence, AMG evidence); domain audit of conclusions not found |

*Sources.*
[VirMake README](https://github.com/Rounge-lab/VirMake), [VirMake preprint](https://doi.org/10.1101/2025.02.07.637044),
[VirMake docs](https://virmake.readthedocs.io/en/latest/), [releases](https://github.com/Rounge-lab/VirMake/releases);
[ViWrap paper (iMeta 2023)](https://pmc.ncbi.nlm.nih.gov/articles/PMC10751022),
[ViWrap README](https://github.com/AnantharamanLab/ViWrap);
[What the Phage paper (GigaScience 2022)](https://pmc.ncbi.nlm.nih.gov/articles/PMC9673492),
[README](https://github.com/replikation/What_the_Phage);
[Hecatomb paper (GigaScience 2024)](https://pmc.ncbi.nlm.nih.gov/articles/PMC11148595),
[README](https://github.com/shandley/hecatomb);
[ViroProfiler paper (Gut Microbes 2023)](https://pmc.ncbi.nlm.nih.gov/articles/PMC10072060),
[releases](https://github.com/deng-lab/viroprofiler/releases);
[VIRify README](https://github.com/EBI-Metagenomics/emg-viral-pipeline);
[nf-core/phageannotator](https://nf-co.re/phageannotator/);
[nf-core/viralmetagenome](https://nf-co.re/viralmetagenome/);
[CSCCD-MetagenomeFlow README](https://github.com/Jxuanrui/CSCCD-MetagenomeFlow).

*For our wording.*

- ViroStack's **scope** (three viral callers, CheckV tiers, a vOTU catalog, breadth-filtered abundance,
  annotation, host prediction, optional MAG track) overlaps with all of these. "Comprehensive virome pipeline"
  is not distinctive: VirMake, ViWrap, ViroProfiler, WtP and Hecatomb each describe an end-to-end or modular
  workflow. A count of modules (35) is a fact about ViroStack, not a comparison.
- **Modularity** is shared (VirMake: modular steps and pre-assembled input; ViWrap: eight functions; WtP:
  seven independent modules). Do not claim "modular" as a differentiator.
- **Reproducibility** is claimed by ViWrap ("standardized and reproducible"), WtP and ViroProfiler (containers).
  "Reproducible" without qualification is generic; say what is recorded (frozen release, environments by
  package, database receipts).
- **Result reuse across runs and verified reuse**: none of the sources above describes it. This is the best
  candidate for a factual comparison, stated as "of the pipelines reviewed, none documents ..." with the list.
  It is **not** a claim that no tool does this (the survey cannot show that), and Snakemake's own caching and
  Nextflow's `-resume` are general engine features that were not surveyed (see
  [snakemake-features](snakemake-features.md) for what the repository tested).
- **Audit of conclusions** (host-read counting, contamination affecting a headline result, replicate count):
  none found among the pipelines read, though Hecatomb's aim of removing false-positive viral annotations and
  CSCCD-MetagenomeFlow's step validator and evidence sidecars are near neighbours and must be named when the
  audit feature is described.
- **Agent-operable virome workflow**: CSCCD-MetagenomeFlow (5 stars, MIT, created 2026-09-23, pushed 2026-11-10)
  describes skill cards, MCP servers and a virome chain for gut metagenomes. It is a recent neighbour that
  sits in the roadmap's candidate space (agent skills plus virome plus provenance). Its README was read in
  part (searched for the topics above); its code was not.

## 5. Result audit and reporting standards for viral genomes

### 5.1 MIUViG

*What it is.* Roux S, et al. (2019), *Minimum Information about an Uncultivated
Virus Genome (MIUViG)*, Nature Biotechnology 37: 29-37,
[doi:10.1038/nbt.4306](https://doi.org/10.1038/nbt.4306), online December 2018. An extension of the MIxS
standard of the Genomic Standards Consortium for reporting uncultivated virus genomes: virus origin, genome
quality, annotation, taxonomic classification, biogeographic distribution and in-silico host prediction. It
defines three quality categories (genome fragment; high-quality draft, at least 90% of the expected genome or
predicted complete; finished). Points the text makes that bear on this project: (a) quality estimation has no
contamination threshold, because no tool existed to estimate virus contamination at the time; (b) abundance
estimated by read mapping should be reported with the nucleotide identity and coverage thresholds used and
estimates of false-positive and false-negative rates; (c) data should be deposited with INSDC resources
(abundance as ENA "Analysis" records). Whether the MIxS checklist for MIUViG has changed since 2019 was not
established; the MIxS site lists a `Miuvig` checklist, but its page for that checklist could not be read
(404 on the guessed address).

*Source.* [PMC full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC6871006/);
[MIxS site](https://genomicsstandardsconsortium.github.io/mixs/).

*For our wording.* The roadmap's deposit tables must name which MIUViG fields are filled and from which
product; until that mapping exists, "MIUViG-compliant" is not a claim ViroStack can make (design notes §8 also
says to confirm current requirements before implementing). The reporting advice in (b) is already close to
what `viral_abundance` records (breadth threshold 90% in the default; see the changelog); the identity
threshold and error-rate estimates are not covered by what this survey saw, so "addresses the MIUViG
recommendation on abundance reporting" would be an overstatement. "Records the coverage-breadth threshold
used for abundance, as MIUViG asks for thresholds to be reported" is accurate.

### 5.2 CheckV

*What it is.* Nayfach S, et al. (2021), *CheckV assesses the quality and completeness of
metagenome-assembled viral genomes*, Nature Biotechnology 39: 578-585,
[doi:10.1038/s41587-020-00774-7](https://doi.org/10.1038/s41587-020-00774-7). Identifies closed genomes,
estimates completeness by comparison with a database of complete genomes (76,262 genomes with direct terminal
repeats, clustered to 39,117 at 95% ANI), and removes host regions flanking proviruses. It reports a
confidence level for completeness estimates based on AAI.

*Source.* [PMC full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC8116208/). Read: abstract, introduction,
results on the method and database; the quality-tier definitions were not read.

*For our wording.* CheckV is used by VirMake, ViroProfiler, WtP, VIRify, nf-core/phageannotator and ViroStack.
"CheckV-based quality reporting" is common practice and cannot be presented as a feature of ViroStack alone.
Any statement that a CheckV tier equals a MIUViG category must come from a mapping that was read and
confirmed; this survey did not read one.

### 5.3 False-positive handling

Hecatomb (see section 4) states false-positive viral annotation as its main problem and handles it with
tiered database searches at read level. It does not address contig-level conclusions such as host-read
counting. This is the closest published statement of the problem to the roadmap's audit idea
([design notes §9](design-notes.md#9-auditable-virome-conclusions)).

## 6. Agent-operable bioinformatics workflows

### 6.1 Protocols and conventions

- **Model Context Protocol (MCP).** An open standard for connecting AI applications to tools, data sources and
  workflows. [Introduction](https://modelcontextprotocol.io/docs/getting-started/intro). A protocol, not a
  bioinformatics claim.
- **Agent Skills.** Reusable filesystem-based resources that give an agent domain instructions, loaded on
  demand. [Anthropic documentation](https://docs.claude.com/en/docs/agents-and-tools/agent-skills/overview).
- **AGENTS.md.** An open, plain-Markdown convention for agent instructions at the repository root, read by
  several coding agents. [agents.md](https://agents.md/). ViroStack's `AGENTS.md` follows it.

*For our wording.* "Ships AGENTS.md and skills" is following existing conventions. The distinctive part, if
any, is the content: workflow-specific decision rules, `NEXT:` steps printed by the tools, and tested examples
(which the roadmap says are acceptance-tested; that test is not done).

### 6.2 Bioinformatics-specific agent work

- **Galaxy MCP server** (galaxyproject/galaxy-mcp, created 2025-03-25, pushed 2026-11-14; Python on PyPI as
  `galaxy-mcp` and a TypeScript implementation): lets agents connect to Galaxy, search and execute tools, list
  and invoke workflows (including workflows from the Intergalactic Workflow Commission) and follow their
  invocations. [README](https://github.com/galaxyproject/galaxy-mcp).
- **BioContextAI** (2025, Nature Biotechnology; DOI 10.1038/s41587-025-02900-9): a community hub and registry
  for biomedical MCP servers. Only the Europe PMC record (title, year, journal) was read; its content is
  **unconfirmed**. [Europe PMC record](https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=DOI:10.1038/s41587-025-02900-9&format=json).
- **Alam K, Roy B (2025), *From Prompt to Pipeline*** (arXiv 2507.20122): tests whether GPT-4o, Gemini 2.5
  Flash and DeepSeek-V3 can generate Galaxy and Nextflow workflows; a small expert-reviewed study of
  generation, not an agent benchmark. [arXiv](https://arxiv.org/abs/2507.20122).
- **Community repositories pairing Snakemake with MCP or agent skills**, found by a GitHub search on
  2026-11-16 (all small, young and unreviewed): `cylin2022/hermes` (Snakemake workflows behind an MCP server;
  genome annotation, RNA-seq and similar, not viral), `zzlyk/bioagent` (variant analysis with an MCP tool
  surface and provenance-complete run directories), `octopode/skillz` (Snakemake best-practice agent skills),
  and CSCCD-MetagenomeFlow (section 4). They show that Snakemake plus MCP plus skills is already a common
  combination. [Hermes](https://github.com/cylin2022/hermes), [BioAgent](https://github.com/zzlyk/bioagent),
  [skillz](https://github.com/octopode/skillz).
- **Clew** (QuietFlare/clew, created 2026-08-21, AGPL-3.0): reads lineage records from Nextflow, Snakemake and
  other engines and produces impact decisions for bad inputs, with decisions sealed as evidence that can be
  checked offline. It is about run lineage, not virome interpretation, but "audit" and "evidence" overlap in
  vocabulary. [README](https://github.com/QuietFlare/clew).

*For our wording.* "Agent-friendly workflow" cannot be claimed as new; Galaxy has an official MCP server, and
several small projects combine Snakemake with MCP or skills. A defensible, narrower statement is about
what ViroStack's tools print (status JSON with a fixed schema, `NEXT:` steps, error codes with documentation)
and the bundled virome-specific skills. Whether a model of the intended class operates ViroStack well is
decided only by the final acceptance suite (D5), not by any statement here.

## Claims we can make

Each claim names its evidence. "Repo" means the repository's own document; the verification level of the
capability is in [evidence](../evidence.md) and must be checked at the moment of writing.

| # | Claim (suggested wording) | Evidence |
|---|---|---|
| C1 | ViroStack is a configurable Snakemake workflow for viral discovery, vOTU catalog construction, annotation, abundance and optional microbial genome analysis, built from existing tools. | Repo: README overview and module guide. Context: scope overlaps VirMake, ViWrap, ViroProfiler (section 4). No novelty implied. |
| C2 | Each run records the frozen code release, effective configuration, environments and database receipts it used, and `resume` refuses a changed identity. | Repo: README Highlights, CHANGELOG (identity, `IDN002`). Say what is recorded; do not compare with other tools. |
| C3 | `extend --from-run` and `add` build on a finished run by reusing products checked against stored hashes. | Repo: CHANGELOG (`extend`, `add`, reuse comparison). Survey: none of the virome pipelines in section 4 documents cross-run reuse. Phrase as "of the pipelines we reviewed". |
| C4 | The default abundance protocol keeps a sample-vOTU pair only above a stated reference-breadth threshold and records the threshold, in line with MIUViG's request to report mapping thresholds. | Repo: CHANGELOG (`breadth_filtered`, 90%). Source: MIUViG (5.1). Do not say it satisfies the MIUViG abundance recommendation. |
| C5 | Contamination flags are reported as flags with an explicit `unresolved` state, not as filters. | Repo: CHANGELOG (`contamination_flags`). Context: MIUViG has no contamination threshold (5.1); Hecatomb filters at read level (5.3). |
| C6 | Tools print a next step and a documentation link for every error, and `status --json` follows a versioned schema. | Repo: CHANGELOG (`virostack.status/1`), `docs/usage/status-schema.md`, `docs/usage/errors.md`. Not a comparison claim. |
| C7 | The repository ships instructions for AI coding assistants in the AGENTS.md convention, with skills installable by one command. | Repo: AGENTS.md, `skills/`. Convention: agents.md (6.1). |
| C8 | Snakemake provides module imports, tag or commit pinning, pinned conda environments and RO-Crate reporting; ViroStack builds on these. | Sections 1.1, 2.3, 3.2. Use only to show that ViroStack stands on the ecosystem. |

Claims that may be made **only after** the feature exists and its check passes:

| Claim | Wait for | Notes from the survey |
|---|---|---|
| A project lock binds configuration, databases and release; upstream updates do not change an existing project | A1 merged, tested | Snakedeploy pins the upstream workflow only (1.1). |
| Exports a Workflow Run RO-Crate | Exporter written and validated with `roc-validator`; profile level stated | A Snakemake reporter exists (3.2); decide plugin or own exporter first. |
| Deposit tables follow MIUViG/MIxS | Field mapping read from the current MIxS checklist | 5.1. |
| Audit checks over product tables | D1 implemented, positive, negative and empty cases tested, Mock15 run | Name Hecatomb, CSCCD-MetagenomeFlow and Clew as neighbours. |
| `SUGGEST:` lines in `status`, `check`, `plan` | C1, C5 packages merged | Not a novelty claim. |
| A DeepSeek-class model operates ViroStack acceptably | Final acceptance suite (D5) | Not claimable from any source here. |

## Words to avoid

| Avoid | Why | Use instead |
|---|---|---|
| first, only, unique, novel framework | A survey of about thirty sources cannot show absence; neighbours exist in every claim area (sections 1-6). | Describe what ViroStack records or does; compare only with named tools and "of those reviewed". |
| auditable virome conclusions, audit | The `audit` command (D1) is tested on hand-made records only; "audit" also names run-lineage tools (Clew). | "Provenance-recording workflow" now; "result checks over product tables" after D1. |
| submission-ready, RO-Crate export, MIUViG-compliant | `export` and `crate` exist, tested on hand-made records only; no deposit tables yet; a plugin exists (3.2). | Say what exists; wait for validation. |
| lock, locked, pinned project | The project lock exists (`virostack.lock`) and pins the release only; Snakedeploy and conda pin files already use "pin". | "Frozen release" (existing), "project lock" only after A1. |
| reproducible (alone), guarantees reproducibility | Generic; used by ViWrap, WtP and others; depends on databases and hardware. | "Records the code, environments and database receipts used." |
| FAIR, compliant, standard-conforming | Not tested against any standard. | Name the standard and the check that was run. |
| validated, production-ready, benchmarked | The changelog states production claims are gated; Mock15 is not run. | Use the level in [evidence](../evidence.md). |
| agent-native, AI-powered, autonomous | Galaxy MCP and others exist; no acceptance suite yet. | "Ships AGENTS.md and skills"; "tools print next steps". |
| comprehensive, all-in-one, end-to-end | Used by VirMake, ViWrap, ViroProfiler, WtP. | State the module list. |
| modular, pluggable (as a differentiator) | VirMake, WtP, ViWrap describe modular designs; nf-core has a module specification. | State the mechanism (module directory, `include`). |
| "no Snakemake RO-Crate reporter exists" | False since 2026-11-05 (3.2). | Cite the plugin. |
| "reproduces the original study" | Roadmap decision: not claimed without a rerun. | Per roadmap README, "default configuration with differences listed". |

## Consequences for the roadmap

Applied after the owner's review on 2026-11-16:

1. [Design notes §7](design-notes.md#7-ro-crate-export) now names `snakemake-report-plugin-rocrate` (v0.1.0 from
   2026-11-05), drops the `wrroc` name and the "maintenance not confirmed" sentence, and leaves the exporter
   choice open until a trial run shows what the plugin records (use it plus a ViroStack extension, or map our
   records to the profile ourselves).
2. The [roadmap README](README.md) links this survey instead of saying none exists, and keeps the rule that
   "unique" needs the survey's support.
3. [Design notes §11](design-notes.md#11-risks) lists the added neighbours (CSCCD-MetagenomeFlow, Clew, Galaxy MCP).
4. The documentation navigation lists this page.

Still to do: README wording (package F4) should be drawn from the C-table above.

## Before release

Re-check on the day the README is finalised: VirMake (journal version, releases), the Snakemake rocrate plugin
(releases, PyPI, what it records for databases), WtP and Hecatomb releases, CSCCD-MetagenomeFlow, any new
Snakemake or Nextflow agent integration, the current MIxS MIUViG checklist, and whether a systematic search
(PubMed, bioRxiv, GitHub topics for "virome", "phage", "vOTU") finds further pipelines. Not read and worth
reading: Snakemake's documentation on caching between workflows and `--rerun-triggers`; the Nextflow
documentation on `-resume`, `-r` and its data-lineage feature; the ViWrap and Hecatomb documentation on
version recording; `roc-validator` documentation.

## Source register

Depth: **full** = whole page or README read; **part** = specific sections read after searching the text for
the topics of this survey; **meta** = metadata only (title, date, release list). All were fetched on
2026-11-16.

| Source | Depth |
|---|---|
| Snakedeploy: deploy workflows page and overview | full |
| Snakemake: Distribution and Reproducibility, Modularization | part |
| Snakemake workflow catalog: catalog page, home | full |
| nf-core: semantic versioning, use the template, pass lint tests, RO-Crate requirement, lint and sync CLI pages, module lint, module specification (general) | full except module specification (part) |
| nf-core/tools, snakedeploy, nf-prov, Snakemake rocrate plugin releases (GitHub API) | meta |
| Workflow Run RO-Crate page; arXiv 2312.07852 abstract | full / abstract |
| Snakemake rocrate plugin README and catalog page | full |
| UoM `ro-crate_snakemake_tooling` README | full |
| nf-prov README and researchobject.org page | full |
| Galaxy training tutorial (RO-Crate) | part (introduction and setup) |
| VirMake README, bioRxiv full text | full / part |
| VirMake docs index; release list | part / meta |
| ViWrap paper (PMC), README | part (searched for versions, reuse, reproducibility, logs) |
| What the Phage README and paper | full README / part paper |
| Hecatomb README, paper, docs index | full README / part paper / part |
| ViroProfiler paper, release list | part / meta |
| VIRify README, nf-core/phageannotator page, nf-core/viralmetagenome page | part |
| MIUViG (PMC6871006) | part (abstract, quality, contamination, reporting sections) |
| CheckV (PMC8116208) | part |
| MIxS site | part (checklist list only; MIUViG checklist page not read) |
| MCP introduction, Agent Skills overview, agents.md | part |
| Galaxy MCP README and repository metadata | part |
| BioContextAI | meta (Europe PMC record only) |
| arXiv 2507.20122 | abstract |
| Hermes, BioAgent, skillz, Clew, CSCCD-MetagenomeFlow READMEs and repository metadata | part to full; code not read |
