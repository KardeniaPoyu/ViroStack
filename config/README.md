# Configuration interface, schema version 1

For the common reads-to-abundance analysis use a recipe: `python scripts/pipeline.py init --project /data/study-a --recipe reads-to-votu-abundance` (recipes are data in `config/recipes/`; the result is an ordinary editable config). Create a project with `python scripts/pipeline.py init --project /data/study-a`. It creates `configs/default/config.yaml`, copies available module parameter files and creates an empty sample-table header without launching an analysis. Enable the intended modules and populate the table when those modules require samples before checking/running.

The main configuration declares `schema_version`, `defaults_contract`, `project`, `assay`, `samples`, `run`, `databases`, `inputs` and `modules`. Unknown fields are errors. `assay` is `metagenome` or `virome`; enriched viromes must not silently become microbial-community evidence. `schema_version` remains 1. `defaults_contract` is required; `init` writes the current ID (the `id` in `defaults_contract.json`). [The contract](defaults_contract.json) contains a semantic hash of the module templates, which remain the only source of default values. The loader also retains the historical ID-to-hash binding, so changing template values requires a new contract ID. A changed template or unavailable contract fails before defaults are applied. An older internal configuration without the field is rejected because its omitted values cannot be reconstructed safely from today's templates.

## Paths and composition

- `project.root` is absolute or relative to the main configuration file.
- Data paths, database paths, database receipt paths and the run directory resolve against `project.root`.
- Module parameter files and the database configuration file resolve against the main configuration file declaring them.
- No directory-wide YAML discovery or implicit current-project selection is performed.
- A module uses either a `config` file or inline `parameters`, not both. Parameters are checked against the version's module template. Unspecified parameters receive that version's documented template defaults; the effective configuration is captured for execution.

```yaml
schema_version: 1
defaults_contract: 3
project:
  id: study-a
  root: ../..
assay: metagenome
samples: samples.tsv
run:
  directory: runs/catalog-001
databases: databases.yaml
inputs: {}
modules:
  viral_detection:
    enabled: true
    config: modules/viral_detection.yaml
```

This excerpt is illustrative, not a complete runnable analysis: provide assemblies or enable their required upstream producer, and configure the selected tool databases. An omitted module is disabled. A false module never becomes enabled because a later target needs its output.

## Samples and existing inputs

For analyses using only global inputs (for example, IMG/VR annotation of an existing viral catalog), set `samples: null`, omit `samples`, or provide a header-only table; no placeholder sample is needed. Sample-based modules require at least one sample. A declared table path must exist.

The TSV columns are `sample`, `read1`, `read2`, `contigs`, `viral_candidates`. `sample` must be unique and use letters, digits, dots, underscores or hyphens, beginning with a letter or digit. Required file columns depend on the selected modules. Do not fill unused fields with fake paths.

Global `inputs` can explicitly provide a `viral_catalog`, `proteins`, `gff` or `mags` directory for supported downstream tasks. A candidate FASTA and a dereplicated catalog are different objects. User sequence identifiers are preserved; an imported file does not acquire a fabricated history of tool execution.

The workflow uses enabled upstream producers or explicitly supplied input files. It does not interpret a file placed at an internal output path as permission to skip identity checks. Read-based abundance still needs reads; contextual gene analysis needs the appropriate sequence and coordinate relationships.

## Resource locations

The database configuration is a mapping keyed by the resource names required by selected tools:

```yaml
checkv:
  path: /shared/references/checkv/v1.5/data
  version: v1.5
  manifest: reference-receipts/checkv.json
```

Register an existing resource using [the resource manager](../docs/usage/databases.md). Directory resources require a matching content receipt for execution. Structure checks are not content identity and neither one proves a scientific smoke test. Do not enter `ready`, `pass` or a made-up database version.

Scheduler account, partition, memory, runtime and concurrency belong in a [profile](../profiles/README.md). Tool choices, filtering thresholds and input identities remain in this configuration. A profile does not authorize submission by itself.

## Changing or upgrading a configuration

Use a new analysis configuration/run when changing scientific inputs, selected tools, thresholds, resource versions or executed code. Same-identity retries retain their previous attempts; see [recovery](../docs/usage/recovery.md). To materialize all effective module parameters under the **current matching defaults contract** into a new file, run:

```bash
python scripts/pipeline.py migrate --config /data/study-a/configs/default/config.yaml \
  --output /data/study-a/configs/migrated/config.yaml --run runs/migrated-001
```

`--run` is relative to `project.root` unless absolute. The command preserves the old file, writes a new configuration and adjacent `.diff`, and refuses existing outputs or the old run path. It writes absolute project, sample and database-configuration paths so moving the new config does not change those references. It does not launch an analysis. If the old defaults contract is unavailable, this code release refuses to infer historical omitted values; use the matching old release and its verified frozen effective configuration before a separately reviewed cross-contract migration.

## Product → input bindings for `extend`

`python scripts/pipeline.py extend --from-run OLD_RUN ...` ([recovery](../docs/usage/recovery.md#adding-a-module-to-finished-work-extend)) binds a finished run's products to the inputs below, disables the producing module in the new configuration and records the source (top-level `reuse:` field, a path to the record JSON or the same mapping inline; written by `extend`, not by hand). The table is data in [reuse.yaml](reuse.yaml); a binding exists only where the consumer exists in this release, and a consumer that already names another file is a conflict, never overwritten.

| Reused module | Product (in the source run) | Bound to |
|---|---|---|
| `assembly` | `results/assembly/{sample}/contigs.fna` | samples table `contigs` |
| `viral_detection` | `results/viral_detection/{sample}/candidates.fna` | samples table `viral_candidates` |
| `viral_catalog` | `results/viral_catalog/representatives.fna` | `inputs.viral_catalog` |
| `viral_catalog` | `members.tsv`, `clusters.tsv` (together) | `result_summary` `imports.members`, `imports.clusters` |
| `viral_abundance` | `votu_counts_breadth_filtered.tsv`, `votu_tpm.tsv`, `votu_rpkm.tsv`, `votu_mean_depth.tsv` (together) | `result_summary` `imports.counts/tpm/rpkm/mean_depth` |
| `viral_abundance` | `votu_tpm.tsv` | `amg_evidence.abundance`, `functional_summary.mge.abundance` (if `mge.enabled`), `viral_diversity.abundance` (policy `breadth_filtered`, the default) |
| `viral_abundance` | `coverm_primary/votu_tpm.tsv` | `viral_diversity.abundance` (policy `primary`) |
| `viral_abundance` | `coverm_strict/votu_tpm.tsv` | `viral_diversity.abundance` (policy `strict`) |
| `viral_annotation` | `dramv/native.tsv` (if DRAM-v was selected) | the single DRAM-v import: `result_summary.imports.dramv`, `amg_evidence.annotations`, `functional_summary.mge.annotations` (flag-corrected again in the new run) |
| `viral_annotation` | `genomad/taxonomy.tsv`, `phabox/native.tsv`, `eggnog/native.tsv` (selected tools) | `result_summary` `imports.genomad/phabox/eggnog` |
| `mag_catalog` | `results/mag_catalog/genomes` (directory) | `inputs.mags` |

Not bound (never reused automatically): `viral_quality`, IMG/VR annotation (its import needs a metadata companion), KEGG abundance inputs, MAG quality/taxonomy tables, mapping BAMs and every other product. A consumer in the new configuration that is not enabled receives nothing.

For AI-assisted use, start with [the use skill](../skills/virome-use/SKILL.md). This file and the relevant module configuration are the normal source of operating context; private research history is not required.
