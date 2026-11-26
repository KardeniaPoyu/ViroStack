# Configuration interface, schema version 1

For the common reads-to-abundance analysis use a recipe: `python scripts/pipeline.py init --project /data/study-a --recipe reads-to-votu-abundance`; for the full virome analysis (diversity, taxonomy, lifestyle, hosts, gene sharing, AMG evidence, MAGs) `--recipe reads-to-virome-ecology`; when you already have a dereplicated vOTU catalog from another pipeline, `--recipe catalog-to-virome-ecology` (set `inputs.viral_catalog` to its FASTA; reads are mapped to it for abundance, or import existing matrices as the comments in the generated config describe) (recipes are data in `config/recipes/`, or a recipe file anywhere given as `--recipe PATH.yaml`; the result is an ordinary editable config). To continue a run of another workflow whose first stages finished, `init --project DIR --import-layout LAYOUT.yaml --from-run RUN_DIR --from-stage NAME` checks that run against a layout file and writes the samples table and a configuration that use its files in place ([import layouts](../docs/usage/import-layouts.md)). Create a project with `python scripts/pipeline.py init --project /data/study-a`. It creates `configs/default/config.yaml`, copies available module parameter files and creates an empty sample-table header without launching an analysis. Enable the intended modules and populate the table when those modules require samples before checking/running.

The main configuration declares `schema_version`, `project`, `assay`, `samples`, `run`, `databases`, `inputs` and `modules`. Unknown fields are errors. `assay` is `metagenome` or `virome`; enriched viromes must not silently become microbial-community evidence. `schema_version` remains 1. The module templates in `modules/NAME/config.yaml` are the only source of default values. Every run records its effective configuration (all defaults merged) in `RUN/provenance/attempts/ID/effective-config.json`, and that effective configuration is part of the run's identity. Upgrading ViroStack can therefore change the defaults a **new** run gets ([CHANGELOG](../CHANGELOG.md)); an existing run is never continued with changed defaults (`resume` refuses, `IDN002`). A `defaults_contract` line left in an older configuration is ignored with a notice.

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
    config: overrides/viral_detection.yaml
```

Here `overrides/viral_detection.yaml` is a user file beside the project configuration. The shipped parameter template is `modules/viral_detection/config.yaml` in the checkout.

To run this excerpt you would also provide assemblies (or enable their producer) and the tool databases. An omitted module is disabled. A false module never becomes enabled because a later target needs its output.

## Samples and existing inputs

For analyses using only global inputs (for example, IMG/VR annotation of an existing viral catalog), set `samples: null`, omit `samples`, or provide a header-only table; no placeholder sample is needed. Sample-based modules require at least one sample. A declared table path must exist.

The TSV columns are `sample`, `read1`, `read2`, `contigs`, `viral_candidates`. `sample` must be unique and use letters, digits, dots, underscores or hyphens, beginning with a letter or digit. Required file columns depend on the selected modules; leave unused ones empty.

Global `inputs` can explicitly provide a `viral_catalog`, `proteins`, `gff` or `mags` directory for supported downstream tasks. A candidate FASTA and a dereplicated catalog are different objects. `inputs.viral_candidates` is a candidate FASTA for the samples whose `viral_candidates` column is empty; it names no sample, so `viral_catalog` collects it once with an empty `sample_id`, and `viral_quality`, which judges each sample's own candidates, refuses it (`CFG015`). User sequence identifiers are preserved, and an imported file is recorded as an external input.

`inputs.products` imports versioned products by name; a module reads `import.NAME`. One run reads one abundance set: viral_diversity, amg_evidence, functional_summary, result_summary and the other summaries all take it from the same source. When an imported `abundance_set@1` and this run's viral_abundance are both available, or two abundance sets are imported, set `inputs.abundance_set` to `import.NAME` or `viral_abundance`. Without that choice planning stops (`CFG023`). With a single source available, it is used. A module setting that names a set (`viral_diversity.policy`, `lifestyle_summary.abundance_product`) must name one of that source.

The workflow uses enabled upstream producers or explicitly supplied input files. A file placed at an internal output path is not treated as a finished product. Read-based abundance still needs reads; contextual gene analysis needs the appropriate sequence and coordinate relationships.

## Resource locations

The database configuration is a mapping keyed by the resource names required by selected tools:

```yaml
checkv:
  path: /shared/references/checkv/v1.5/data
  version: v1.5
  manifest: reference-receipts/checkv.json
```

`manage.py ... --write-config` fills these entries ([databases](../docs/usage/databases.md)). Directory resources need a matching content receipt for execution; `version` is the release you actually have.

Scheduler account, partition, memory, runtime and concurrency belong in a [profile](../profiles/README.md). Tool choices, filtering thresholds and input identities stay in this configuration.

## Changing or upgrading a configuration

Use a new analysis configuration/run when changing scientific inputs, selected tools, thresholds, resource versions or executed code. Same-identity retries retain their previous attempts; see [recovery](../docs/usage/recovery.md). To add modules to a finished run without changing anything else, enable them and run `python scripts/pipeline.py add --config CONFIG` ([recovery](../docs/usage/recovery.md#adding-modules-to-a-finished-run-add)). To pin today's defaults in your own file, copy the values you rely on from `modules/NAME/config.yaml` into the module's `parameters`; the effective values of every run are recorded either way.

## Product → input bindings for `extend`

`python scripts/pipeline.py extend --from-run OLD_RUN ...` ([recovery](../docs/usage/recovery.md#adding-a-module-with-other-changes-extend)) binds a finished run's products to the inputs below, disables the producing module in the new configuration and records the source (top-level `reuse:` field, a path to the record JSON or the same mapping inline; written by `extend`, not by hand). Each producing module declares its bindings in `module.yaml`, as in [the abundance module](../modules/viral_abundance/module.yaml). A binding applies when its consumer exists in this release. A consumer that already names another file causes extend to report a conflict.

| Reused module | Product (in the source run) | Bound to |
|---|---|---|
| `assembly` | `results/assembly/{sample}/contigs.fna` | samples table `contigs` |
| `viral_detection` | `results/viral_detection/{sample}/candidates.fna` | samples table `viral_candidates` |
| `viral_catalog` | `results/viral_catalog/representatives.fna` | `inputs.viral_catalog` |
| `viral_catalog` | `members.tsv`, `clusters.tsv` (together) | `result_summary` `imports.members`, `imports.clusters` |
| `viral_abundance` | the matrices of the source run's `default_policy` from that policy's folder (`coverm_primary/`, `coverm_strict/` or `breadth_filtered/`; never the unprefixed copies): `votu_counts_breadth_filtered.tsv`, `votu_tpm.tsv`, `votu_rpkm.tsv`, `votu_mean_depth.tsv` (together). A source run of a release before these folders (B4-D5) has other `viral_abundance` rules and is refused | `result_summary` `imports.counts/tpm/rpkm/mean_depth` |
| `viral_abundance` | `votu_tpm.tsv` and `votu_counts_breadth_filtered.tsv` of the source run's `default_policy` (together) | `functional_summary.kegg.tpm`, `kegg.counts` (if `kegg.enabled`): the KEGG abundance adapter converts them in the new run, so its long tables stay under the new run's records and come from the same set as `result_summary`'s |
| `viral_abundance` | `votu_tpm.tsv` of the source run's `default_policy` | `amg_evidence.abundance`, `functional_summary.mge.abundance` (if `mge.enabled`), `viral_diversity.abundance` (policy `default`, the template value) |
| `viral_abundance` | `breadth_filtered/votu_tpm.tsv`, `coverm_primary/votu_tpm.tsv`, `coverm_strict/votu_tpm.tsv` | `viral_diversity.abundance` (policy `breadth_filtered`, `primary` or `strict`) |
| `viral_annotation` | `dramv/native.tsv` (if DRAM-v was selected) | the single DRAM-v import: `result_summary.imports.dramv`, `amg_evidence.annotations`, `functional_summary.mge.annotations` (flag-corrected again in the new run) |
| `viral_annotation` | `genomad/taxonomy.tsv`, `phabox/native.tsv`, `eggnog/native.tsv` (selected tools) | `result_summary` `imports.genomad/phabox/eggnog` |
| `viral_annotation` | `imgvr/native.tsv` (if IMG/VR was selected; BLAST hits only) | `result_summary.imports.imgvr`. `imports.imgvr_metadata` is a database table, not a run product: it stays what the new configuration names |
| `catalog_quality` | `results/catalog_quality/quality_summary.tsv` (CheckV on representatives) | `result_summary.imports.checkv`, `amg_evidence.quality_summary`, `marker_tree.quality_summary` |
| `catalog_quality` | `results/catalog_quality/contamination.tsv` (CheckV host and viral regions; with `quality_summary` for the same consumer) | `amg_evidence.checkv_contamination` |
| `host_prediction` | `results/host_prediction/prediction/native/Host_prediction_to_genus_m90.tsv` (iPHoP genus table) | `result_summary.imports.iphop` |
| `crispr_host_prediction` | `results/crispr_host_prediction/host_evidence.tsv` | `result_summary.imports.crispropendb` (state `completed`, origin `imported` in the new summary: the producer's `status.json` is not carried over) |
| `contamination_flags` | `results/contamination_flags/votu_flags.tsv` | `result_summary.imports.contamination_flags` (state `completed`, origin `imported`), `amg_evidence.contamination_flags` |
| `mag_catalog` | `results/mag_catalog/genomes` (directory) | `inputs.mags` |

`host_prediction` is compared together with the MAG catalog chain (mode `custom`/`both` reads MAGs), so enabling or changing MAG modules in the new configuration means iPHoP is not reused. Its `custom_prediction` (mode `both`), `virus_host_evidence.tsv` and `iphop_tool_evidence.tsv` are not bound: `mag_virus_integration` reads host evidence only while `host_prediction` is enabled.

Not bound (never reused automatically): `viral_quality` and `gene_sharing` (their consumers read them only from the same run; no import exists), the KEGG summary's long `kegg.abundance`/`kegg.metadata` tables (run products of no module; a configuration that names them also gets `kegg.tpm`/`kegg.counts` bound, which `check` refuses: keep one pair), MAG quality/taxonomy tables, mapping BAMs and every other product. A consumer in the new configuration that is not enabled receives nothing.

Step-by-step configuration help: [the use skill](../skills/virome-use/SKILL.md).
