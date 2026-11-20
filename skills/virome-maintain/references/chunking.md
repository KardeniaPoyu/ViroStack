# Chunking: one step split over many nodes

Read this when: a step is too slow as one job (a catalog-wide CheckV, annotation or search), you add a
module with such a step, or a user asks to spread one step over several nodes. Use this kit; do not write
a new splitter.

You need: the module's rule file, its template (`config.yaml` in `modules/NAME/`, or
`modules/NAME/config.yaml`), the tool's documentation, and [testing](testing.md).

## Decide first: may this step be split?

Split only when the result for one record (sequence, genome, protein, read pair) does not depend on the
other records. Then the merged result of the pieces equals the unsplit result.

- Yes, usually: per-sequence classifiers and quality tools, per-genome quality, searches of queries
  against a fixed database (E-values depend on the database, not on other queries), gene calling in
  metagenome mode.
- No: anything that compares records with each other or estimates from all of them: clustering,
  dereplication, gene-sharing networks, trees, assembly, binning, diversity, a score calibrated on the
  input, `hmmsearch` E-values over the targets (unless `-Z` is fixed).
- Unsure: read the tool's documentation and test it. The survey of the built-in steps is
  [chunking-survey](../../../docs/development/chunking-survey.md).

Record the reason in a comment next to the chunked rules and in the module's documentation.

## How it works

- `workflow/scripts/lib/chunks.py`: `split-fasta` writes contiguous pieces in input order, balanced by
  sequence length (a piece may be empty when there are fewer records than pieces); `merge-tables` joins
  tables in the order given, keeps the first header and refuses a different header. In Python:
  `split_fasta`, `merge_tables`, and `equal_when_split`, the test every chunked step needs.
- The template declares `chunks: {STEP: 1}`. Every key under `chunks:` is operational (`pipeline.py
  upgrade` marks it `[operational]`) and must default to 1 (`scripts/module_conformance.py`, and
  `tests/test_chunks.py` for every shipped template).
- The rule file reads `CTX.chunk_count("NAME", "STEP")`. With 1 the module keeps its unsplit rule, so a
  default run plans exactly what it planned before; above 1 it uses Snakemake's scatter-gather.
- The count comes only from the project configuration: `modules.NAME.parameters.chunks.STEP`. A native
  `--set-scatter` is refused (`RUN008`). Changing the count changes the run's effective configuration,
  so it starts a new run; `resume` refuses it like any changed setting.

## Write the chunked rules

Copy `examples/modules/contig_gc/rules.smk`. Its shape:

```python
if CTX.enabled("NAME"):
    NAME_CHUNKS = CTX.chunk_count("NAME", "STEP")
    if NAME_CHUNKS == 1:
        rule NAME_step:  # the unsplit rule, unchanged
            ...
    else:
        scattergather:
            NAME_STEP=NAME_CHUNKS,

        rule NAME_step_split:   # lib/chunks.py split-fasta
            output:
                ensure(scatter.NAME_STEP(CTX.work("NAME", "{{sample}}", "pieces", "{scatteritem}.fna"))),
        rule NAME_step_piece:   # the tool on one piece
            input:
                CTX.work("NAME", "{sample}", "pieces", "{scatteritem}.fna"),
        rule NAME_step_merge:   # lib/chunks.py merge-tables, same final output path as the unsplit rule
            input:
                gather.NAME_STEP(CTX.work("NAME", "{{sample}}", "pieces", "{scatteritem}.tsv")),
```

Rules to keep:

1. The scatter-gather name is `MODULE_STEP` (names are global across the workflow).
2. Escape every other wildcard in `scatter.` and `gather.` patterns with double braces (`{{sample}}`);
   without that Snakemake fails with "No values given for wildcard".
3. The merge rule writes the same final path, with the same columns and row order, as the unsplit rule,
   so nothing downstream changes.
4. A piece may be empty: the piece rule must accept an empty input (the tool, or a guard in the script).
5. Each chunk rule has its own log and benchmark with `{scatteritem}` in the path.
6. Several output files per piece (a table and a FASTA): merge each in piece order.

## Test it

1. Script or tool level: `equal_when_split(run, fasta_text, pieces, tmp_path)` for several piece counts,
   including more pieces than records (see `examples/modules/contig_gc/tests/test_contig_gc_chunks.py`).
2. DAG level: with no override the plan has the unsplit rule only; with `chunks.STEP: 3` it has the split,
   three pieces per sample and the merge (see `tests/test_chunks.py`).
3. `python scripts/plan_fingerprint.py check`: with the default of 1 every scenario is unchanged. A
   changed command or environment in any scenario means the unsplit path changed: fix that first.
4. For a module above `<=L2`: before users raise the count, compare split and unsplit outputs from a real
   run on the cluster and record it in the [evidence table](../../../docs/development/evidence.md)
   (ask the owner before submitting jobs).

## If you see

- `No values given for wildcard 'sample'`: a wildcard in a `scatter.`/`gather.` pattern is not escaped.
- `chunks.STEP must default to 1`: the template raised the default; a project raises it, not the module.
- `modules.NAME.parameters.chunks.STEP is not in the module template` (`CFG005`): add the key to the template.
- `header differs from the first table's`: a piece wrote other columns; the tool's output is not uniform.
