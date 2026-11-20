# Modular result summaries

Format and migration design for the result-summary adapters and contributed features. The workflow
module contract and the public TSV contracts continue to define the release.
Harness plugins under `plugins/` install agent-facing entry points. This
design concerns readers of scientific results inside the workflow.

## Responsibilities

| Layer | Inputs | Responsibilities | Outputs |
| --- | --- | --- | --- |
| Snakemake routing | Enabled modules and explicit imports | Resolve file paths, pair native products with their own producer status, read the selected abundance policy, declare every input in the DAG | Named native files and status paths |
| Source adapter | One declared source and its native schema | Check row shape and keys, normalize source-specific records, retain source labels and native identifiers | A keyed set of source-specific records |
| Summary integration | Canonical representative catalog, source records and their states | Validate catalog membership, join source records, apply named methods, keep values and evidence states separate | The current `annotation.tsv`, `abundance.tsv`, `sources.tsv` and status |
| Consumers | Published summary tables or explicit upstream products | Declare the columns and evidence they need and compute one output family | Existing lifestyle, taxonomy, host, AMG and delivery outputs |

A source adapter never acquires a resource, schedules work, picks a taxonomy
priority, or imputes a zero. The DAG owns those dependencies. A missing
selected file fails planning or execution. An unselected source is
`disabled`. A successful selected source may have `no_hits`,
`empty_candidates` or `filtered_all`. Imports retain `origin=imported`
and the selected input path. Native states are translated by `lib/states.py`
and published in the public vocabulary. An adapter error prevents publishing a
successful status.

## Supported readers

```yaml
modules:
  result_summary:
    enabled: true
    parameters:
      table_adapters: [genomad, phabox, iphop, imgvr, dramv, abundance]
  mag_virus_integration:
    enabled: true
    parameters:
      function_adapter: typed
```

Put external inputs under the existing import fields. When a producer is
enabled, the rule uses its declared artifacts unless an explicit import
overrides them.

| Reader | Source contract | Published through |
| --- | --- | --- |
| geNomad | Representative `seq_name` and `lineage` from the taxonomy table | Taxonomy, abundance-weighted composition and provenance |
| PhaBOX | `Accession` and `Lineage`, with native lifestyle and host fields when present | Taxonomy, lifestyle and host coupling |
| iPHoP | One imported genus TSV, or the native schema-1 record and its declared prediction directory. Native records bind the catalog SHA-256 and both genus/genome tables. Several genus candidates per representative are supported. | Host fields and host coupling |
| IMG/VR | Alignment and UVIG metadata together. Accepts current BTOP and historical 14-column alignments. Representative lengths and chosen UVIG metadata are checked. | Existing novelty, taxonomy and host outputs |
| DRAM-v | Corrected annotations keyed by scaffold and recorded ORF. Validates claims of positions and coordinates when supplied. The flag correction producer remains in the DAG. | Annotation, KEGG aggregation and AMG consumers |
| Abundance | Counts, TPM, RPKM and mean depth together. Validates representative and ordered sample axes. Native status and available external policy markers are declared inputs. | Wide inputs to the existing long abundance, lifestyle, host and downstream joins |
| MAG functions | Typed long table keyed by MAG, database, annotation and annotation type. A supplied status must agree with each MAG × database group and any recorded distinct KO count. | Existing MAG functional evidence and virus–MAG join |

The named path keeps the existing native normalizers and analytical
thresholds. A valid input has the same published TSV and result status under
both routes. Malformed tables, attached status without its source, conflicting
policy labels, and receipted abundance files from different results fail
before publishing a successful summary. Imported abundance without a complete
receipt can still be used with its set identity recorded as unverified.
The selected paths, timestamps and receipt checks are governed by the release
and run records.

`summary/build.py` accepts `--table NAME=PATH` for geNomad and PhaBOX.
`--adapter NAME` selects the iPHoP, IMG/VR, DRAM-v or abundance bundle
among the files supplied by `--sources`. Its abundance status and marker
flags name only files the rule has declared. A configured adapter for a
disabled source receives no invented rows or observation state.

The geNomad taxonomy reader requires `lineage`. A raw virus summary with
`taxonomy` can contain provirus regions and belongs at the region/evidence
grain. The separate option
`taxonomy_policy: phabox_without_genomad_class` controls the family method.

For MAG functions, a native producer supplies its own table and status.
An imported `mag_function_status` may be supplied explicitly with
`function_adapter: typed`. Without that status, missing annotation evidence
retains `no_annotations_or_not_assessed`.

## Contributed vOTU feature contract

The [catalog composition module](../../../examples/modules/catalog_stats/module.yaml) declares an
input type and the files it provides in `module.yaml`.

```yaml
requires: [viral_catalog]
provides:
  composition:
    type: votu_features@1
    table: composition.tsv
    status: status.json
    fields:
      gc_fraction: {type: number, unit: fraction}
```

The rule reads `CTX.input_product("viral_catalog")`. The same input may be a
catalog generated in this execution or an explicitly configured `inputs.viral_catalog` FASTA.
Sample-based modules can declare `sample_assembly` and use `CTX.input_product("sample_assembly", sample)`.
The controller checks that the declared inputs are available to enabled modules.

Select `result_summary.parameters.feature_products: [catalog_stats.composition]`.
The table has one unique `votu` per row and exactly the declared fields. The allowed
field types are `string`, `integer`, `number` and `boolean`. Numbers must be finite,
booleans use `true` and `false`, and `NA` and an empty cell remain missing values.
The table may omit representatives. A measured zero remains numeric zero. The
status JSON has `output_schema_version: 1`, `catalog_sha256`, `table_sha256` and a
public `state`. Use `completed` for nonempty tables, `no_hits` or `filtered_all`
for applicable empty results, and `empty_candidates` for an empty catalog.

The summary writes fields such as `catalog_stats__composition__gc_fraction`
with their units and types in `status.json` under `feature_columns`. `sources.tsv`
records the product's status and origin. It verifies the exact FASTA bytes and
table hashes before combining results. Tables from a different catalog, including
one reusing the same vOTU IDs, fail the check.

For an external producer, set `result_summary.parameters.feature_imports` to a list
of JSON manifest paths. Each manifest specifies `schema_version: 1`, a unique `name`,
and `product` with the same fields as the native declaration above. Its table and
status paths resolve relative to the manifest. Its columns are prefixed by `import__NAME__`.

`extend --reuse catalog_stats` can carry the declared table and status into a new
run when that run selects `catalog_stats.composition`. Both native files, the
source catalog, the providing code and the declaration must still match. The new
summary retains the qualified columns and records `origin=imported`. An ordinary
contributed module can also declare `reuse` in its manifest, using the same file-to-configuration
binding format as [the abundance declaration](../../../modules/viral_abundance/module.yaml).

## Caller inputs and selection

The viral-detection rule uses the named caller adapters in the ordinary DAG. A caller
adapter emits selected identifiers and sequence records. The merge joins exact sequence
identity and records exact and overlapping support independently. The quality stage can
set the number of distinct exact callers in `community_min_exact_callers` (default `2`,
`0` removes this evidence criterion). The viral-gene and quality criteria keep their
existing roles. The merged evidence, IDs and record order are independent of this cutoff.

`viral_detection.genomad_candidate_import` accepts a schema-1 JSON manifest with
`tool_version` and a `samples` map. Each sample entry has `assembly_sha256`, `path`
(relative to the manifest), `sha256` for the candidate FASTA, and `state` (`completed`
or `no_hits`). These are previously selected whole-contig calls. Each ID and sequence
must match that sample's exact assembly record. This option reads existing files and
can be used with the three native caller routes or by itself. The source state and
SHA-256 values become part of the candidate merge record.

## Adding or changing a reader

1. Declare its stable name, native join keys and companion files. Specify
   whether the keys identify representatives, ORFs, candidate regions, samples
   or MAGs. Declare all files in the rule and hold the same release identity
   through planning, execution and reuse.
2. Normalize into existing fields. Put thresholds, taxa priorities,
   deduplication and weighted summaries in the consumers. Keep adapter
   functions in the frozen release; configuration selects them by name.
3. Exercise the named and legacy paths for the same valid inputs. Compare
   TSV and state bytes, including genuine empty results. Test invalid headers,
   duplicate keys, missing companions, producer-state mismatches and moved
   or mixed inputs. Use `verify_contracts.py --require-product-receipts` to
   verify outputs of a completed native run.
4. Update this table and the data dictionary for interface changes. Record
   changes to methods or identifiers separately in the changelog. A planning
   check proves routing. Tool equivalence requires running the real tool.
