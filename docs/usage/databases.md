---
description: "Resources live outside the code and the projects, in versioned directories, and the registry declares each resource's version, official source, access mode and required files."
---
# Reference resources

Resources live outside the code and the projects, in versioned directories. The
[registry](../../resources/databases/registry.yaml) declares each resource's version, official
source, access mode and required files; [resource acquisition](resource-acquisition.md) gives the
route for each one. Step-by-step setup: [databases skill reference](../../skills/virome-use/references/databases.md).

`python scripts/pipeline.py check --config FILE` prints, for every database the project still
needs, what it is, its access type, the commands with your paths filled in and a documentation
link (on stderr; the same list is under `database_guidance` in the JSON on stdout).
`manage.py list` and `manage.py plan --resource ID --root REF_ROOT` show the registry entries,
destination, builder, space estimate (or "unknown") and validation scope. `manage.py` uses this
checkout's registry unless `--registry` is given.

## Access types

| Resource | Access | Route |
|---|---|---|
| `checkv` | automatic recipe | `manage.py build --resource checkv --root REF_ROOT --write-config DB_YAML` downloads, unpacks, checks and writes the receipt; `plan` and `fetch` review or only download |
| `virsorter2` | tool setup | `manage.py tool-setup --resource virsorter2 --root REF_ROOT --write-config DB_YAML` (Linux x86_64 and conda; `--dry-run` first) |
| `vibrant`, `vibrant_models` | tool setup, run by hand | VIBRANT's setup writes into its own installation, so `tool-setup` does not run it. Follow the [acquisition guide](resource-acquisition.md#vibrant-and-vibrant_models), then `register` each with `--version LABEL` |
| `dvf_models` | manual | `models/` of the DeepVirFinder PyTorch protocol at a pinned upstream commit (USC-RL v1.0, non-commercial); check its checksums, then `register` it ([steps](resource-acquisition.md#dvf_models)). Not needed with `deepvirfinder: false` |

Other resources are listed in [resource acquisition](resource-acquisition.md). For a registry
entry whose version is `user-supplied`, `--version LABEL` pins the release you actually have
([version labels](resource-acquisition.md#version-labels-for-user-supplied-resources)). The code
stores no login credentials; sign-in and licence steps are the user's.

## `--write-config`

`build`, `tool-setup` and `register` accept `--write-config PROJECT_DATABASES_YAML`, which adds or
updates the resource's `path`, `version` and `manifest` (receipt) in the project's `databases.yaml`:

- Other entries and comments are kept. If a line edit cannot be proven correct the file is
  rewritten and the old bytes are kept as `databases.yaml.bak`.
- An entry that already names a different path is refused; `--replace` repoints it and keeps the
  previous file as `.bak`.
- The refusal happens before the receipt is written (and before `tool-setup` starts), so a refused
  command leaves no stray receipt or half-made resource.

## Tool setup

For resources a tool prepares with its own command (currently VirSorter2: `virsorter setup`),
`tool-setup` avoids locating Snakemake's hashed Conda environment:

1. It builds the pinned environment from `workflow/envs/<tool>.yaml` in
   `REF_ROOT/.tool-envs/<tool>-<spec hash>` (reused when present), with `conda`, `mamba` or
   `micromamba` from `--conda-exe` or `PATH`.
2. It runs the setup with `conda run -p PREFIX` into a fresh staging directory under
   `REF_ROOT/.staging`, under the per-resource lock, logging to `REF_ROOT/.logs`. VirSorter2 runs
   `virsorter setup --skip-deps-install`: it downloads the database but solves no environment into
   it (ViroStack runs VirSorter2 with `--use-conda-off` in the pinned `virsorter2` environment). The
   setup's Snakemake records (`.snakemake/`) are moved to `REF_ROOT/.logs/<resource>-<version>.records`
   and its empty `conda_envs/` is removed; a non-empty `conda_envs/` fails the setup.
3. It validates the result against the registry patterns, writes a schema 2 `manifest.json` and
   publishes `REF_ROOT/<resource>/<version>/{data,manifest.json}` atomically.

The version label defaults to `<pinned tool version>-setup<YYYYMMDD>` because upstream does not
version these databases. Existing version or staging directories are never reused or overwritten:
a ready resource is not upgraded in place and a failed attempt stays for diagnosis, so retry with
a new `--version`. `--dry-run` prints every path and command and changes nothing (works on macOS
and without conda); real execution needs Linux x86_64.

## Downloads and builds

`fetch` only downloads; `build` also fetches if the archive is absent, then decompresses and
indexes (run it on a permitted compute allocation; `--threads N`). Downloads use HTTPS, temporary
files and recorded source identity; an interrupted transfer resumes only with a compatible source
identity or an expected checksum. Archives with traversal paths, links or special files are
rejected. Failed preparation stays under `.staging` and is never published as ready. Builders are
named implementations (`diamond_protein`, `blast_nucleotide`, `hmmpress`); shell commands from
configuration are never executed. Reference preparation never runs implicitly during an analysis.

### Scheduled preparation

To prepare resources as Snakemake jobs, write a YAML file with absolute `registry`, canonical
`resource_root`, a new `operation_root` for this invocation and a `resources` list:

```yaml
registry: /data/preparation/registry.yaml
resource_root: /shared/references
operation_root: /data/preparation/attempt-001/operations
resources: [checkv]
```

```bash
snakemake -s /path/to/workflow/workflow/DatabaseSnakefile \
  --configfile /data/preparation/config.yaml --directory /data/preparation \
  --profile /data/profiles/slurm -n
```

Remove `-n` to execute. Every invocation, including a retry or a reuse, needs a fresh operation
root: an existing operation receipt or log for a selected resource is refused, never overwritten.
Snakemake owns only the operation receipt and log; the manager alone publishes canonical data and
manifests under `resource_root` after validation. Existing canonical versions are fully checked in
the compute job before reuse, and an empty, unknown, incomplete or damaged version path is kept and
rejected rather than cleaned. The manager does not submit jobs itself.

## What registration checks

Registration (`register`, `build`) reads the whole resource once. It rejects an HTML or error page
saved as data, a truncated or non-gzip `.gz` (streamed to the end), a `.hmm` without the `HMMER3`
header, a half-present `hmmpress` (`.h3f/.h3i/.h3m/.h3p`) or BLAST (`.nsq/.nin/.nhr`,
`.psq/.pin/.phr`) index set, and an `hmmpress` builder output with no index. Errors name the file.
A `.dmnd` is checked only as non-empty and not HTML.

Record counts (FASTA records, TSV rows without header, HMM models; plain files up to 1 GiB and any
`.gz`) are written to the receipt as `records_observed`. A registry entry may add `min_records` or
`expected_records` (`{file pattern: count}`) to catch a filtered or truncated library; `plan`
prints them.

A schema 2 directory receipt identifies every regular file by relative path and content hash, plus
directory membership; symlinks and special files are rejected. A file resource is identified as a
single file. Receipts are written outside the resource and never overwritten. Schema 1 subset
receipts are not complete: register again to a new receipt path and keep the old one.
`--structure-only` records no content identity and is not enough for execution. An official
checksum, when the registry has one, is checked separately from local hashes. DRAM needs content
checks: a CONFIG with a null search channel other than `kegg` and `uniref`, or an empty description
table for a channel it sets up, is incomplete. `kegg` and `uniref` may be null (no KEGG licence,
`--skip_uniref`; their description tables are then empty) when KOfam (`kofam_hmm` and
`kofam_ko_list`) gives the KO assignments; the receipt's `dram_config` lists the channels set up and
absent, for the methods text.

## How runs re-check

The receipt stores a size/mtime snapshot. At run start the controller compares only the file list,
sizes and mtimes, and re-hashes a file whose mtime moved; the receipt's content identity enters the
run identity. A same-size, same-mtime edit is not seen at run start; check explicitly:

```bash
python workflow/scripts/databases/manage.py verify --resource ID --receipt RECEIPT.json          # sizes and mtimes
python workflow/scripts/databases/manage.py verify --resource ID --receipt RECEIPT.json --full   # every byte
```

`verify` also prints `records_observed`. Receipts without a snapshot are fully re-hashed at every
run start until registered again.

## Existing resources

Register a copy that already exists instead of downloading another:

```bash
python workflow/scripts/databases/manage.py register --resource checkv \
  --source /shared/existing-checkv --receipt /data/study-a/reference-receipts/checkv.json \
  --write-config /data/study-a/configs/default/databases.yaml
```

Use the file itself for a file database (for example a DIAMOND index) and the directory for a
bundle. For a version not in the bundled registry, keep a project-specific copy of the registry
with truthful version, pattern and provenance entries (`--registry`).

## Updating and sharing

New versions go into new directories; existing projects keep their recorded versions. Preparation
takes a per-resource/version lock; a stale lock needs its owner investigated, not deleted.
Analysis-time configuration, caches and custom host databases go in run-specific or separately
versioned locations, and shared resources stay read-only during analyses. Official download links
are sources, not redistribution permission.
