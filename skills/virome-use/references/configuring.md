# Configuring a project

Read this when: you must choose modules, fill the sample table, start from existing files
(assemblies, viral candidates, a catalog), run several analyses in one study, or open an old
configuration.

You need: the project's configuration file (`CONFIG`), the user's goal and their input files.
Parameter meanings live in [configuration](../../../config/README.md) and in each module file
`config/modules/NAME.yaml`; read the ones you will enable.

## Steps

1. Pick the starting point from the user's goal:

   | User goal | Start with |
   |---|---|
   | Paired reads to vOTU catalog and abundance | `python scripts/pipeline.py init --project DIR --recipe reads-to-votu-abundance` |
   | Paired reads to the full virome analysis: diversity, taxonomy, lifestyle, hosts, gene sharing, AMG evidence and MAGs | `python scripts/pipeline.py init --project DIR --recipe reads-to-virome-ecology`; read-based profiles and similarity panels are off, with comments saying how to turn them on |
   | The same with the mp75 workflow's settings (continuing an mp75 project, or results comparable with it) | `python scripts/pipeline.py init --project DIR --recipe mp75-compatible`; what differs from mp75 is listed in [mp75-compatible](../../../docs/usage/mp75-compatible.md) |
   | Same, without DeepVirFinder | The recipe; then set `deepvirfinder: false` in the generated config |
   | Host reads present | The recipe; then enable `host_filter` with a host FASTA (comment in the config) |
   | Existing assemblies | The recipe with `qc` and `assembly` set to `enabled: false`; fill the `contigs` column |
   | Existing viral candidates | Plain init; enable `viral_quality`/`viral_catalog`; fill `viral_candidates` |
   | Existing viral catalog (+ reads for abundance) | Plain init; set `inputs.viral_catalog`; enable only downstream modules |
   | Something extra on a finished run | Not a new config by hand: read [adding-analyses](adding-analyses.md) |

   Plain init is `python scripts/pipeline.py init --project DIR`. It writes
   `DIR/configs/default/config.yaml`, `databases.yaml`, a `modules/` folder and an empty
   `samples.tsv`. All modules start disabled. From a clean git checkout, init also writes
   `DIR/virostack.lock`, which pins the project to this code; it prints one line saying so or why not.

2. Turn modules on or off only in `CONFIG`, under `modules:`, with `enabled: true` or
   `enabled: false`. A module entry uses either `parameters:` (inline) or `config:` (a file),
   never both. Unknown fields are errors (`CFG005`).

3. Fill `samples.tsv` (tab-separated). Columns: `sample`, `read1`, `read2`, `contigs`,
   `viral_candidates`. Fill only the columns that the enabled modules need.
   - A module that works only on global inputs (for example annotation of a given catalog) needs
     no samples: use `samples: null` or a header-only table.
   - If you see `CFG012`: an enabled module needs samples. Add real samples or disable it.
   - If you see `CFG015`: a module needs an input. Either fill the column / `inputs.*`, or enable
     the producer module. Ask the user which one they want.

4. Keep disabled modules disabled. If a downstream module needs a product, give an existing file
   (`contigs`, `viral_candidates`, `inputs.viral_catalog`, `inputs.proteins`, `inputs.gff`,
   `inputs.mags`) or explain which producer must be enabled. A candidate FASTA and a
   dereplicated catalog are different inputs.

5. Give each distinct analysis its own `run.directory` (for example `runs/catalog-001`,
   `runs/annotation-001`). One study may hold several configurations; see
   [projects and runs](../../../docs/usage/running.md#projects-configurations-and-runs).

6. Validate after every edit:

   ```bash
   python scripts/pipeline.py check --config CONFIG
   python scripts/pipeline.py plan --config CONFIG
   ```

   Report the enabled modules, the missing resources and the planned jobs.

## Old or foreign configurations

- The file must contain `schema_version: 1`. A leftover `defaults_contract:` line is ignored with
  a notice; you may delete it.
- Module defaults come from the release the project runs: the one in `PROJECT/virostack.lock`, or
  this checkout's `config/modules/*.yaml` when there is no lock. Pulling new code does not change a
  locked project; `upgrade --config CONFIG` lists the defaults and files that would change, and
  `--accept` (only with the user's agreement) moves the lock ([project lock](../../../docs/usage/running.md#project-lock)).
  Each run records its effective values in `RUN/provenance/attempts/ID/effective-config.json`.
  To keep a value fixed even across accepted upgrades, write it into the module's `parameters`.

## If you see

- `CFG010`: `run.directory` or an input is inside a forbidden place. Use a run directory inside
  the project but not equal to it, and keep inputs outside every run directory.
- `CFG013`: MAG binning or community profiles need `assay: metagenome`. Ask the user; do not
  switch the assay just to pass the check.
- `RUN001`: Snakemake could not load the workflow. The message above `NEXT:` names the field.
- `LCK002`: a lock is written only from a clean git checkout. Ask the user about the uncommitted
  files the message lists; do not commit or discard them yourself.
- `NOTICE: no project lock`: the project runs whatever is checked out. Offer the user
  `lock --config CONFIG` (or `lock --from-run RUN` when the project already has runs).
