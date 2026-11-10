# Configuring a project

Read this when: you must choose modules, fill the sample table, start from existing files
(assemblies, viral candidates, a catalog), run several analyses in one study, or open an old
configuration.

You need: the project's configuration file (`CONFIG`), the user's goal and their input files.
Parameter meanings live in [configuration](../../../config/README.md) and in each module file
`config/modules/NAME.yaml`. Read only the modules you will enable. Do not copy their values here.

## Steps

1. Pick the starting point from the user's goal:

   | User goal | Start with |
   |---|---|
   | Paired reads to vOTU catalog and abundance | `python scripts/pipeline.py init --project DIR --recipe reads-to-votu-abundance` |
   | Same, without DeepVirFinder | The recipe; then set `deepvirfinder: false` in the generated config |
   | Host reads present | The recipe; then enable `host_filter` with a host FASTA (comment in the config) |
   | Existing assemblies | The recipe with `qc` and `assembly` set to `enabled: false`; fill the `contigs` column |
   | Existing viral candidates | Plain init; enable `viral_quality`/`viral_catalog`; fill `viral_candidates` |
   | Existing viral catalog (+ reads for abundance) | Plain init; set `inputs.viral_catalog`; enable only downstream modules |
   | Something extra on a finished run | Not a new config by hand: read [adding-analyses](adding-analyses.md) |

   Plain init is `python scripts/pipeline.py init --project DIR`. It writes
   `DIR/configs/default/config.yaml`, `databases.yaml`, a `modules/` folder and an empty
   `samples.tsv`. All modules start disabled.

2. Turn modules on or off only in `CONFIG`, under `modules:`, with `enabled: true` or
   `enabled: false`. A module entry uses either `parameters:` (inline) or `config:` (a file),
   never both. Unknown fields are errors (`CFG005`).

3. Fill `samples.tsv` (tab-separated). Columns: `sample`, `read1`, `read2`, `contigs`,
   `viral_candidates`. Fill only the columns that the enabled modules need.
   - A module that works only on global inputs (for example annotation of a given catalog) needs
     no samples: use `samples: null` or a header-only table. Never invent a placeholder sample.
   - If you see `CFG012`: an enabled module needs samples. Add real samples or disable it.
   - If you see `CFG015`: a module needs an input. Either fill the column / `inputs.*`, or enable
     the producer module. Ask the user which one they want.

4. Keep disabled modules disabled. If a downstream module needs a product, give an existing file
   (`contigs`, `viral_candidates`, `inputs.viral_catalog`, `inputs.proteins`, `inputs.gff`,
   `inputs.mags`) or explain which producer must be enabled. A candidate FASTA and a
   dereplicated catalog are different inputs.

5. Give each distinct analysis its own `run.directory` (for example `runs/catalog-001`,
   `runs/annotation-001`). One study may hold several configurations; see
   [projects](../../../docs/usage/projects.md).

6. Validate after every edit:

   ```bash
   python scripts/pipeline.py check --config CONFIG
   python scripts/pipeline.py plan --config CONFIG
   ```

   Report the enabled modules, the missing resources and the planned jobs.

## Old or foreign configurations

- The file must contain `schema_version: 1` and `defaults_contract:` with the ID this checkout
  supports (look at a freshly generated config to see the current ID).
- If you see `CFG008` (no `defaults_contract`): ask the user which release wrote it. Add the
  current ID only if they confirm it was written for current defaults.
- If you see `CFG009` (contract not available): ask the user for the release it was made with.
  Do not edit the contract number to make the error go away.
- To write all effective settings into a new file and a new run (old file is not changed):

  ```bash
  python scripts/pipeline.py migrate --config OLD.yaml --output NEW.yaml --run runs/NEW-RUN
  ```

  It also writes `NEW.yaml.diff`. `--run` is relative to `project.root` unless absolute.
  - If you see `MIG002`: the output exists. Choose a new output path; do not overwrite.

## If you see

- `CFG010`: `run.directory` or an input is inside a forbidden place. Use a run directory inside
  the project but not equal to it, and keep inputs outside every run directory.
- `CFG013`: MAG binning or community profiles need `assay: metagenome`. Ask the user; do not
  switch the assay just to pass the check.
- `RUN001`: Snakemake could not load the workflow. The message above `NEXT:` names the field.
