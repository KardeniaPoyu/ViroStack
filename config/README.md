# Configuration interface, schema version 1

Create a project with `python scripts/pipeline.py init --project /data/study-a`. It creates `configs/default/config.yaml`, copies available module parameter files and creates an empty sample-table header without launching an analysis. Enable the intended modules and populate the table when those modules require samples before checking/running.

The main configuration declares `schema_version`, `project`, `assay`, `samples`, `run`, `databases`, `inputs` and `modules`. Unknown fields are errors. `assay` is `metagenome` or `virome`; enriched viromes must not silently become microbial-community evidence.

## Paths and composition

- `project.root` is absolute or relative to the main configuration file.
- Data paths, database paths, database receipt paths and the run directory resolve against `project.root`.
- Module parameter files and the database configuration file resolve against the main configuration file declaring them.
- No directory-wide YAML discovery or implicit current-project selection is performed.
- A module uses either a `config` file or inline `parameters`, not both. Parameters are checked against the version's module template. Unspecified parameters receive that version's documented template defaults; the effective configuration is captured for execution.

```yaml
schema_version: 1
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

Use a new analysis configuration/run when changing scientific inputs, selected tools, thresholds, resource versions or executed code. Same-identity retries retain their previous attempts; see [recovery](../docs/usage/recovery.md). Configuration migrations write a new file and show differences rather than rewriting old projects.

For AI-assisted use, start with [the use skill](../skills/virome-use/SKILL.md). This file and the relevant module configuration are the normal source of operating context; private research history is not required.
