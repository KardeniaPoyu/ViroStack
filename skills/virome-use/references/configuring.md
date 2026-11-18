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
   | An mp75 (microplastic_75) run finished Stage 1 or Stage 2; continue it here | `python scripts/pipeline.py init --project DIR --from-mp75 MP75_RUN --from-stage stage1` (or `stage2`); see below |
   | Something extra on a finished run | Not a new config by hand: read [adding-analyses](adding-analyses.md) |

   **Continuing an mp75 run.** `MP75_RUN` is the mp75 run directory (it holds `samples/` and
   `stages/`). `--from-stage stage1` fills `read1`, `read2`, `contigs` and `viral_candidates` from
   mp75's per-sample products and turns off qc, host_filter, assembly and viral_detection; ViroStack
   then runs its own CheckV and clustering. `--from-stage stage2` also imports the vOTU catalog,
   clusters, members and the four abundance matrices and turns off viral_quality, viral_catalog,
   viral_abundance and sample_summary. The recipe defaults to `reads-to-virome-ecology`
   (`--recipe NAME` for another); `--no-mags` leaves the MAG modules off. It writes
   `DIR/configs/from-mp75/config.yaml` (its top comment says what came from where), `samples.tsv`
   and `DIR/inputs/imported-from-mp75.json` (paths, sizes, times, checksums of the small tables).
   mp75 files are read in place, never copied or changed. Everything is checked first; a failure
   writes nothing and prints `MPI001` (stage not finished), `MPI002` (file missing or empty),
   `MPI003` (samples or tables disagree), `MPI004` (options) or `PRJ001` (file exists). Do what its
   `NEXT:` says; never create, touch or edit a file in the mp75 run to get past a check.
   An empty `viral_candidates.fa` is accepted only when mp75's provenance table lists no candidate.
   Pilot first: add `--pilot-samples 3` (and `--pilot-votus 200` for stage2) to the same command; it
   writes `DIR/configs/from-mp75-pilot/config.yaml` with its own samples table and run directory
   under `DIR/inputs/mp75-pilot/`, sharing `configs/from-mp75/databases.yaml`.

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
