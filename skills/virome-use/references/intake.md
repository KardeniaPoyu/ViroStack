# From a sequencing delivery to the sample table

Read this when: a verified delivery sits in `PROJECT/raw/BATCH/` and `samples.tsv` must be made, a
sample has several lanes or a top-up, or file names do not match the provider's sample sheet.

You need: the delivery checked against the provider's checksums ([transferring-data](transferring-data.md)),
the provider's sample sheet if there is one, and the user for every decision below.

## Steps

1. Propose (reads names, first reads and checksum files only; changes nothing):

   ```bash
   python scripts/pipeline.py intake scan PROJECT/raw/BATCH --project PROJECT
   ```

   It writes `PROJECT/intake/BATCH/units.tsv` (one row per read pair) and `report.md`.
2. Review with the rules below. Show the user `report.md` and every change you propose.
3. Edit `units.tsv` only as the user decides: rename a sample, split units into separate samples,
   delete a row that should not be analysed.
4. Build (copies only what must be merged; never touches the delivery):

   ```bash
   python scripts/pipeline.py intake build --project PROJECT --units PROJECT/intake/BATCH/units.tsv
   ```

5. `check --config CONFIG`: it reads every file, compares read counts and read names of each pair,
   and the MD5s in `samples.tsv`. Fix any `INT` error before planning a run.

## Review rules

- Every line under "Ambiguities" is resolved, or the user said in words to accept it.
- Proposed sample names agree with the provider's sheet. A name that differs, or a sheet sample
  with no files, is a question for the user, not a guess.
- Several units for one sample (lanes `L001`/`L002`, a top-up folder) are merged only when the
  user confirms they are the same biological sample. Lanes of one library usually are; a
  re-sequenced new library is the user's call (merge, or keep as separate samples).
- Never merge different samples, and never put treatment, site, replicate or time point into a
  sample name. That information goes in a separate metadata table the user provides.
- Renaming to meet the allowed characters (letters, digits, `_`, `.`, `-`) is fine; write the
  old and new names as a dated row in `PROJECT/PLAN.md`.
- Files without a provider MD5 cannot be checked against the delivery; say so in `PLAN.md`.
- Single files without a partner are not used by the paired workflow; ask what they are.

## What build writes

- One unit: `samples.tsv` points at the delivered files, with the provider MD5s.
- Several units: `PROJECT/inputs/SAMPLE/SAMPLE_R1.fastq.gz` and `_R2`, the units concatenated in
  table order, plus `merge.json` (each source's path, size and MD5). A provider MD5 that does not
  match stops the build (`INT004`). Merged files need disk space equal to the sources.
- Nothing is overwritten: a second build needs `--replace` for `samples.tsv`, and existing merged
  files are never rebuilt in place.
