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

## Implemented path

Set `result_summary.parameters.table_adapters: [phabox, genomad]` to route
the selected files through native readers. The existing `--sources` input
still supplies other tables. Each source can be named once. The rule keeps
all input files and statuses in the DAG for release verification, reuse,
and dry-run inspection. Moving the reader onto
this path preserves the meaning of PhaBOX lifestyle, geNomad ranks and the
consumer's taxonomy policy. The optional
`taxonomy_policy: phabox_without_genomad_class` is a separate method choice.

The new readers validate unique headers, row width, nonblank source keys, and
catalog membership. geNomad reads its per-sequence taxonomy table with
`seq_name` and `lineage`. PhaBOX uses `Accession` and `Lineage`. geNomad's raw
virus summary with a `taxonomy` column contains a different set of entities
that can include provirus regions, so the taxonomy reader rejects it. Both
reader paths use the same native-to-record normalizers. Malformed inputs can therefore be rejected earlier, while
valid outputs retain their schema and contents. A genuine empty result keeps
its header and state. Source status paths from a producer supersede the import
state only when the producer supplied the selected file.

## How to add a reader

1. Name a stable source and its join key. State whether the keys are
   representatives, ORFs, candidates or samples. Provide an input schema and
   a fixture with valid, empty, duplicate and malformed rows. Some sources
   need multiple inputs, such as IMG/VR alignments plus metadata. Declare
   those dependencies together and retain individual file identities.
2. Adapt into existing normalized record fields without changing selection,
   thresholds or analytical decisions. Register the reader statically in the
   release. Arbitrary user-provided Python callbacks and module discovery from
   a result file are outside the interface.
3. Verify actual reader routing with `pipeline.py plan`. Execute legacy and
   adapter paths on the same input. Compare all published TSV and status bytes
   and verify the case where the source is disabled. Run the Linux native test
   and verify product receipts when the controller is available. Record
   changes to identifiers, public fields, thresholds or outputs separately.
4. Give a consumer an explicit capability and table dependency only when
   needed. Keep taxonomy, lifestyle, host and abundance math in consumers.
   Avoid a second result scheduler or an implicit import pipeline.

Next candidates are iPHoP (native status plus checked prediction manifest) and
IMG/VR (alignment and metadata as a bundle). DRAM-v gene evidence, abundance
matrices and MAG functions need separate typed contracts at their own grain.
Do not split the four-matrix abundance set into independent reader selections.
Treat directory membership, multiple policies, imports from older releases and
ambiguous IDs as explicit tests before moving these consumers.
