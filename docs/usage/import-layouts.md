# Import layouts: continue a run of an earlier workflow

A project may have started in another workflow, which finished some stages (reads, assembly, viral
candidates; perhaps also a vOTU catalog and abundance matrices). `init --import-layout` writes a
ViroStack project that uses those products where they are and runs only what comes after them. A
*layout file* says, as data, where the earlier workflow writes each product and how it marks a finished
stage. ViroStack ships no layout for any particular workflow: write one per workflow (and per version
whose directory layout differs), keep it with the project's records, and test it on a mock run first.

## The command

```bash
python scripts/pipeline.py init --project DIR --import-layout LAYOUT.yaml \
  --from-run EARLIER_RUN --from-stage NAME
```

Optional: `--recipe NAME` or `--recipe PATH.yaml` (default `reads-to-virome-ecology`), `--no-mags`
(turn off the modules in the MAG stage), `--pilot-samples K` and `--pilot-votus N` (a pilot on the first K samples and the
first N vOTUs; `--pilot-votus` needs a stage that imports the catalog).

Everything is checked before anything is written. The files of the earlier run are read where they
are; nothing in that run is created, changed or copied, and `--project` may not lie inside it. Then
`init` writes, with `NAME` the layout's `name`:

| File | What it holds |
|---|---|
| `DIR/configs/from-NAME/config.yaml` | The recipe with the products bound and the replaced modules off; its opening comment names the layout file (path, SHA-256), the run, the stage and what came from where |
| `DIR/samples.tsv` | One row per sample folder, with absolute paths into the earlier run |
| `DIR/configs/from-NAME/databases.yaml` | Exactly the databases the generated configuration needs (see below) |
| `DIR/inputs/imported-from-NAME.json` | The import record: layout path and SHA-256, recipe (and recipe file hash), run, stage, marker row, every file used with size and mtime, SHA-256 of the small tables |
| `DIR/NEXT-STEPS.md` | The commands that follow, from `check` to `run` |

A pilot writes `DIR/configs/from-NAME-pilot/config.yaml`, its own samples table, record and table
subsets under `DIR/inputs/NAME-pilot/`, and its own run directory; it shares
`configs/from-NAME/databases.yaml` with the full import, whichever comes first.

The databases file is derived from the generated configuration itself: `init` loads it once with an
empty databases file, as `check` does, and lists every database a selected tool asks for (the
`RES001` list). A database that only a replaced module needs is therefore not listed, and one that a
remaining module needs is, even when the module that usually asks for it is off (DRAM-v with
VirSorter2 context needs the `virsorter2` database although `viral_detection` is replaced). This needs
Snakemake on `PATH`, as `check` does.

## A layout file

```yaml
schema_version: 1
name: lagoon                      # names the outputs: configs/from-lagoon/, imported-from-lagoon.json
description: The Lagoon workflow, version 2 (commit abc1234), directory layout of its runs.
samples:
  folders: per_sample/*           # glob under the run directory; each matching folder is one sample
sample_products:                  # per-sample files; {sample} is the folder name
  reads:
    columns:
      read1: per_sample/{sample}/hostfree/{sample}_R1.fq.gz
      read2: per_sample/{sample}/hostfree/{sample}_R2.fq.gz
    fallback:                     # used only when a primary file is missing or empty
      columns:
        read1: per_sample/{sample}/trimmed/{sample}_R1.fq.gz
        read2: per_sample/{sample}/trimmed/{sample}_R2.fq.gz
      when:
        table: per_sample/{sample}/hostfree/report.tsv
        column: mode
        values: [skipped_no_reference]
        missing_table: allowed
      reason: no host reference in that run
  contigs:
    columns:
      contigs: per_sample/{sample}/assembly/contigs.fasta
  candidates:
    columns:
      viral_candidates: per_sample/{sample}/viruses/candidates.fna
    provenance:
      table: per_sample/{sample}/viruses/candidates.tsv
      id_column: seq_id
    note: union of two detectors
run_products:                     # run-level files, bound as `init --catalog ... --abundance-dir ...` binds them
  catalog: vcat/representatives.fna
  clusters: vcat/clusters.tsv
  members:
    path: vcat/members.tsv
    id_column: joint_id
    sample_column: sample
  counts: quant/votu_counts.tsv
  tpm: quant/votu_tpm.tsv
  rpkm: quant/votu_rpkm.tsv
  mean_depth: quant/votu_depth.tsv
stages:
  per-sample:
    title: Lagoon part A
    marker:
      path: done/per_sample.tsv
      row: {column: step, value: per_sample}
      status_column: state
      pass_value: OK
      sample_count_column: n_samples
    also_finished_by: [catalog]
    sample_products: [reads, contigs, candidates]
    replaces: [qc, host_filter, assembly, viral_detection]
  catalog:
    title: Lagoon part B
    marker:
      path: done/catalog.tsv
      row: {column: step, value: catalog}
      status_column: state
      pass_value: OK
      sample_count_column: n_samples
    sample_products: [reads, contigs]
    run_products: [catalog, clusters, members, counts, tpm, rpkm, mean_depth]
    replaces: [qc, host_filter, assembly, viral_detection, viral_quality, viral_catalog,
      viral_abundance, sample_summary]
```

## Keys

Unknown keys, missing keys and malformed values are refused with `IMP005`, naming the key. Every path
is a template relative to the run directory (no absolute paths, no `..`). Per-sample templates must
contain `{sample}`; run-level ones may not. `{sample}` is the only placeholder.

### Top level

| Key | Required | Meaning |
|---|---|---|
| `schema_version` | yes | `1`, or `2` for the additions in [schema 2](#schema-2-any-import-point-several-markers-converters) |
| `name` | yes | Lower-case letters, digits and hyphens; names the generated files |
| `description` | yes | One or two sentences: which workflow and version the layout describes; copied into the config comment and the record |
| `samples` | yes | `folders`: a glob under the run directory; every matching directory is one sample, named after the folder. Optional `name_pattern`: a regular expression folder names must also match. Names must be valid sample ids (letters, digits, `_`, `.`, `-`, starting with a letter or digit) |
| `sample_products` | no | Product name -> per-sample files (below) |
| `run_products` | no | Role -> run-level file (below) |
| `stages` | yes | Stage name -> what the stage finished (below); `--from-stage` takes one of these names |

### `sample_products`

Each product fills one or more columns of `samples.tsv` (`read1`, `read2`, `contigs`,
`viral_candidates`); the columns of one product always come from the same place.

| Key | Required | Meaning |
|---|---|---|
| `columns` | yes | Column -> template. Every file must exist and be non-empty |
| `fallback` | no | Other files for the same columns, used only when a primary file is missing or empty and `when` allows it. `columns` (the same columns), `when` and an optional `reason` (shown in the config comment) |
| `fallback.when` | yes | `table` (per-sample tab-separated file), `column`, `values` (allowed values of that column in the table's first row) and `missing_table`: `allowed` or `refused` (default). A missing table, an empty table, a table without the column or an empty value count as missing |
| `provenance` | no | For a product of one FASTA column (`contigs` or `viral_candidates`) without fallback: `table` (per-sample tab-separated file) and `id_column`. The FASTA's sequence ids must equal the ids the table lists; an empty FASTA is accepted only when the table lists no id |
| `note` | no | Shown next to the template in the config comment |

For a `viral_candidates` product with `id_column: candidate_id`, set
`provenance.caller_support: true` to expose its sidecar as the optional
`viral_candidates_provenance` column in `samples.tsv`. Set
`viral_quality.parameters.use_imported_candidate_support: true` to use the
column. The quality rule requires a sidecar for every selected sample, even
when its FASTA is empty. With records present, it checks every candidate's
`sequence_sha256` against the uppercase sequence, verifies any recorded
length, and checks that `source_tools` names distinct comma-separated callers.
The default keeps the existing quality path. A run using its own
`viral_detection` products uses their native support table.

### `run_products`

Roles: `catalog` (vOTU representatives FASTA), `clusters` (representative TAB comma-separated
members), `members` (a mapping: `path`, `id_column`, `sample_column`), and the four abundance
matrices `counts`, `tpm`, `rpkm`, `mean_depth` (first column `vOTU`, one column per sample). The
tables must already be in these formats; a layout cannot convert them. `id_column` and
`sample_column` let `init` check the members table against the clusters and the sample folders, but
`result_summary` reads a member by `joint_id` and its sample from `sample_id` (or `sample`): a members
table with other column names is accepted by `init` and refused by `check` and `plan` (CFG021, since
2026-11-20), and needs a copy with these column names as `result_summary.imports.members`. A stage that imports run
products imports the catalog; the matrices come all four or none; members and clusters come together,
and only with the matrices.

### `stages`

| Key | Required | Meaning |
|---|---|---|
| `marker` | yes | The completion marker: `path` (run-level tab-separated table), `status_column`, `pass_value`, optional `row` (`column` and `value` selecting the row; default the first row) and optional `sample_count_column` (must equal the number of sample folders) |
| `also_finished_by` | no | Other stages whose markers also count (a later stage that finished implies this one) |
| `sample_products` | no | Product names this stage imports |
| `run_products` | no | Roles this stage imports |
| `replaces` | yes | ViroStack modules whose work the stage did: switched off in the generated config, their settings dropped, with a comment naming the layout |
| `title` | no | A readable name for messages and comments (default: the stage name) |

A stage that imports `viral_candidates` needs a recipe that reads them (`viral_quality` or
`viral_catalog` enabled); otherwise `init` refuses with `IMP004`.

## What is checked

| Check | Code |
|---|---|
| Option combinations; `--project` outside the run; the stage exists in the layout | [IMP004](errors.md#imp004) |
| The layout file itself | [IMP005](errors.md#imp005) |
| The stage's marker (or a marker of `also_finished_by`) exists and its row records the pass value; sample folders exist | [IMP001](errors.md#imp001) |
| Every file the stage imports exists and is non-empty (except the empty-FASTA rule above); a fallback only when its condition allows it | [IMP002](errors.md#imp002) |
| Marker sample count equals the folders; folder names are sample ids; FASTA ids equal provenance ids; matrices agree with each other, with the catalog and with the folders; every cluster member is in the members table, whose samples all have folders | [IMP003](errors.md#imp003) |
| The generated configuration loads (for example no unknown module parameter in a recipe file) | [IMP006](errors.md#imp006) |
| A converter can convert its product: every identifier matches, none collide, the columns exist (schema 2) | [IMP007](errors.md#imp007) |
| Every module left on downstream of a replaced module finds the product it needs bound (schema 2 and 1) | [IMP008](errors.md#imp008) |
| No file `init` would write exists | [PRJ001](errors.md#prj001) |

## Schema 2: any import point, several markers, converters

Schema 1 knows eleven products. Every other file ViroStack accepts from outside the run (MAGs and their
quality table, recorded CRISPR arrays, annotation tables for the summary, CheckV tables for the AMG
evidence ...) is an *import point*: a field declared once by the module that reads it.
[Import points](../development/import-points.md) lists every one with its scope, kind, contract and
the code that checks it. A `schema_version: 2` layout binds products to import points by name. Everything
of schema 1 stays, with these changes:

- `products:` (top level) maps a product name to `import:` (an import point of scope `run`) and `path:`
  (a run-level template). A point that holds a list takes `paths:` (a list of templates); a point of
  rows (`reference_comparison.catalogs`, `marker_tree.families`) takes `paths:` (its path fields) and
  `row:` (its other fields). `note:` is shown in the config comment. A stage lists the products it
  imports under `products:`; `init` writes each into its field (`inputs.NAME` or
  `modules.MODULE.parameters...`). A product whose module the recipe leaves off is not written; the
  config comment and the record say "not bound".
- `sample_products` may fill any samples-table import point, including `viral_candidates_provenance`.
- Each stage has `markers:` instead of `marker:`, a list of which every one must pass:
  `table_row` (the schema-1 marker), `files_exist` (a list of templates: each file present and non-empty;
  one with `{sample}` is checked for every sample folder) and `nextflow_trace` (`path` of a Nextflow
  trace file, `processes` and `per_sample`, default true: every named process has a task with status
  `COMPLETED` once per sample folder; a task that failed and never completed is refused; a process is
  matched by the trace's `process` column or the task name before ` (`, also after a `WORKFLOW:` prefix).
  A missing marker file means the stage has not finished; `also_finished_by` works as in schema 1.
  Tasks a resumed Nextflow run reports as `CACHED` do not count.
- `convert:` on a product of one path (or a sample product of one column) lists steps, each a mapping with
  one key, applied in order. Tables: `delimiter` (first step: the source's delimiter; the output is
  tab-separated), `rename_columns` (`{OLD: NEW}`), `select_columns` (a list, in output order) and
  `rewrite_ids` (`{column, pattern, replacement}`). FASTA: `rewrite_ids` (`{pattern, replacement}`, the
  header's first word). `pattern` must match a whole identifier; `replacement` may use groups (`\1`) and,
  for a sample product, `{sample}`. An identifier the pattern does not match, or two identifiers rewritten
  to one, is refused (IMP007). The converted file is written to `DIR/inputs/NAME-converted/PRODUCT/[SAMPLE/]`
  (a pilot: `DIR/inputs/NAME-pilot/converted/`); the source is only read. The record lists, per
  conversion, source path and SHA-256, output path and SHA-256 and the steps.

The completeness check (IMP008, both schemas): when a stage replaces a module whose product another
enabled module needs, and no binding, no remaining module and no value in the recipe supplies it, `init`
refuses and names the import point to bind. Which modules need which product is declared with the import
point (`stands_in_for`, and `needed_by` for the shared fields); where a reader can do without the
product, nothing is declared and `check` reports what is missing.

```yaml
schema_version: 2
name: tidepool
description: The Tidepool workflow, version 1 (commit def5678), directory layout of its runs.
samples:
  folders: per_sample/*
sample_products:
  reads:
    columns:
      read1: per_sample/{sample}/trimmed/{sample}_R1.fq.gz
      read2: per_sample/{sample}/trimmed/{sample}_R2.fq.gz
  contigs:
    columns:
      contigs: per_sample/{sample}/assembly/contigs.fasta
    convert:
      - rewrite_ids: {pattern: 'c(\d+)', replacement: '{sample}_contig_\1'}
run_products:
  catalog: vcat/representatives.fna
products:
  arrays:
    import: crispr.import_arrays
    path: crispr/arrays.json
  genomes:
    import: mag_catalog.genomes
    path: mags/genomes
  mag_quality:
    import: mag_catalog.quality_table
    path: mags/quality.csv
    convert:
      - delimiter: ","
      - rename_columns: {Bin: mag_id, Compl: completeness, Contam: contamination}
      - rewrite_ids: {column: mag_id, pattern: 'bin\.(\d+)', replacement: 'MAG_\1'}
      - select_columns: [mag_id, completeness, contamination, selected, genome_sha256]
stages:
  binned:
    markers:
      - table_row: {path: done/catalog.tsv, status_column: state, pass_value: OK}
      - files_exist:
          - mags/quality.csv
      - nextflow_trace: {path: pipeline_info/trace.txt, processes: [ASSEMBLE, BIN]}
    sample_products: [reads, contigs]
    run_products: [catalog]
    products: [arrays, genomes, mag_quality]
    replaces: [qc, host_filter, assembly, viral_detection, viral_quality, viral_catalog, mag_binning,
      mag_quality]
```

`tests/test_layout_import_schema2.py` runs this kind of layout on a mock run and can serve as a template.

## Settings that change what a continued run reports

ViroStack's defaults are not the settings of the source study's production Stage 2. A run that should
match the study sets these under `viral_quality.parameters` (the values of the mp75 route 2 run 002
configuration); the defaults are in `config/modules/viral_quality.yaml`.

| Setting | Default | Study |
|---|---|---|
| `community_min_length` | 1000 | 2000 |
| `min_viral_genes` | 0 (every candidate of the minimum length passes the evidence step) | 1 |
| `community_min_exact_callers` | 2 | 2 |
| `use_imported_candidate_support` | false | true (needs the sidecar above) |
| `community_max_contamination` | 100 | 100 |

With the defaults, every candidate of at least 1000 bp is kept; with the study's values most candidates
fail the evidence step. Compare the candidate and vOTU counts of `viral_quality` `decisions.tsv` with the
source run before reading anything else.

The taxonomy consensus differs from the source workflow in one place. The source takes geNomad's
taxonomy whenever geNomad names a class, so a missing family stays `CLASS_Unclassified`. ViroStack takes
PhaBOX's family when geNomad names none and PhaBOX names the same class (and the same order, if both
name one); the genus is not filled. `annotation.tsv` says which tool a family came from
(`consensus_family_source`) and why a PhaBOX family was not taken (`phabox_family_check`, for example
`class_conflict` when PhaBOX names another class). Family-level counts therefore differ from the source
workflow's by design.

## Testing a layout on a mock run

Before using a new layout on real data, build a mock run with the same directory layout and tiny files,
and run the import on it:

1. For two samples, create every file the layout names: a few reads in each FASTQ (gzip if the
   names say `.gz`), two short contigs, candidate FASTA and provenance table with matching ids (give
   one sample no candidates: an empty FASTA and a header-only table), and the per-sample condition
   tables. For a stage with run products, a catalog, clusters, members and the four matrices with the
   two sample columns.
2. Write each marker table with the pass value and `2` in the sample-count column.
3. `init --import-layout LAYOUT.yaml --from-run MOCK --from-stage NAME --project MOCK-PROJECT` for each
   stage, then point every entry of `configs/from-NAME/databases.yaml` at an existing directory and
   run `check` and `plan`. The plan must contain no job of the replaced modules.
4. Break one thing at a time (delete a contig file, empty a candidate FASTA, change a marker to a
   failed state) and see the import refuse with the expected code.

The repository's own test of this mechanism, `tests/test_layout_import.py`, does exactly this for a
fictional workflow and can serve as a template.

## Reuse recorded MinCED arrays

Enable `crispr` and set `modules.crispr.parameters.import_arrays` to the path of a JSON manifest.
Use the actual recorded identity of the assembly that was passed to MinCED, along with the recorded
MinCED version and repeat threshold. Each selected sample contributes its spacer FASTA and array GFF
as a matched pair. ViroStack verifies their hashes before publishing the sample's files and state.
It then uses the existing spacer matching rule on the selected viral catalog.

Sample fragment of the manifest (use the actual recorded 64-digit SHA-256 strings):

```json
{
  "schema_version": 1,
  "samples": {
    "sampleA": {
      "assembly_sha256": "ASSEMBLY_SHA256",
      "minced_version": "RECORDED_VERSION",
      "min_repeats": 3,
      "spacer_id_style": "minced_raw",
      "spacers": {"path": "sampleA/spacers.fa", "sha256": "SPACERS_SHA256"},
      "arrays": {"path": "sampleA/arrays.gff", "sha256": "ARRAYS_SHA256"}
    }
  }
}
```

Paths are relative to the manifest. For an archive whose FASTA headers already begin with
`sample_id|`, use `sample_prefix` for `spacer_id_style`. For original unprefixed MinCED output,
use `minced_raw`. The configured `min_repeats` must agree with the archive. All selected samples
need entries, including genuine empty results. When an earlier assembly identity is unavailable,
the default `import_arrays: null` detects arrays from the selected assemblies.
