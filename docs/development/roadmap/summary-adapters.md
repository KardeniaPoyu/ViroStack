# Modular result summaries

Format and migration design for the result-summary adapters. The workflow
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
