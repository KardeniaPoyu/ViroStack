# Preparing and attaching reference resources

Resources are separate from the code and user projects. Inspect the [registry](../../resources/databases/registry.yaml); each entry declares its version, official source, access mode and required files. `user-supplied` entries are templates: copy the registry into the project and replace that label with the actual release before registration.

Use the selected registry entry and [resource acquisition guidance](resource-acquisition.md) for its actual source, access requirements, expected layout and preparation route. Those details vary by resource; a registered entry is not a claim that it is installed or scientifically validated.

## Inspect first

```bash
python workflow/scripts/databases/manage.py list --registry resources/databases/registry.yaml
python workflow/scripts/databases/manage.py plan --registry resources/databases/registry.yaml --resource checkv --root /shared/references
```

`list` shows available resource IDs and access modes. For each resource selected by the analysis, inspect its registry entry and `plan` output for the pinned version, source and documentation links, access mode, destination, builder, space estimate and validation scope. Locate each selected resource ID in [resource acquisition](resource-acquisition.md), reading only the relevant sections and, when needed, the linked official instructions. The registry owns the version and file contract; the guide owns acquisition steps. Do not infer required files or commands from a different tool or version.

First check whether an appropriate fixed-version resource already exists on the target machine. If it does, validate and register it as described below, without downloading or modifying it. If absent, distinguish a supported automatic recipe from a manual resource and identify any sign-in, agreement, license acceptance or restricted access that requires the user's participation. Proceed with authorized preparation within the user's resource budget and site policy; otherwise prepare reviewable steps and state the missing authorization or user action.

Unknown space requirements are reported as unknown. Do not substitute an arbitrary small estimate. Review acquisition permissions and disk capacity before downloading. The code stores no login credentials.

## Fastest path: let `check` tell you what is missing

`python scripts/pipeline.py check --config FILE` prints, for every database the project still needs, a block with what it is, its access type (automatic recipe, tool setup or manual), the exact commands with your paths filled in, and the documentation anchor. The JSON on stdout gains a `database_guidance` list with the same content; the blocks go to stderr. Run the commands, then rerun `check`. Every command below takes `--write-config PROJECT_DATABASES_YAML`, which adds or updates that resource's `path`, `version` and `manifest` (receipt) in your `databases.yaml` so nothing is edited by hand:

- Other entries and comments in the file are kept. If a line edit cannot be proven correct the file is rewritten and the old bytes are kept next to it as `databases.yaml.bak`.
- An entry that already names a different path is refused. Pass `--replace` to repoint it; the previous file is then kept as a `.bak` copy.
- The refusal is decided before the receipt is written (and before `tool-setup` starts its work), so a refused command leaves no stray receipt or half-made resource.

`REF_ROOT` below is a directory outside this checkout with enough free disk. Downloads and large builds still need the user's approval.

| Resource | Access | Command |
|---|---|---|
| `checkv` | automatic recipe | `manage.py build --resource checkv --root REF_ROOT --write-config DB_YAML` (downloads, unpacks, checks, writes the manifest; use `plan` and `fetch` first to review or download only) |
| `virsorter2` | tool setup | `manage.py tool-setup --resource virsorter2 --root REF_ROOT --write-config DB_YAML` (Linux x86_64 and conda; add `--dry-run` first) |
| `vibrant`, `vibrant_models` | tool setup, run by hand | VIBRANT's own setup writes into its installation, so `tool-setup` does not run it yet. Follow the [acquisition guide](resource-acquisition.md#vibrant-and-vibrant_models), then `manage.py register --resource vibrant --source HMM_DIR --receipt R.json --write-config DB_YAML` and the same for `vibrant_models` with `--version LABEL` |
| `dvf_models` | manual | `manage.py register --resource dvf_models --source MODEL_DIR --receipt R.json --write-config DB_YAML`; the model bundle's source is still to be confirmed. Delete the entry if `deepvirfinder: false` |

`manage.py` uses this checkout's registry unless `--registry` is given. For a registry entry whose version is `user-supplied`, `--version LABEL` pins the release you actually have without copying the registry (see "Version labels" in [resource acquisition](resource-acquisition.md#version-labels-for-user-supplied-resources)).

### Tool setup (`tool-setup`)

For resources that a tool prepares with its own command (currently VirSorter2: `virsorter setup`), `tool-setup` removes the need to locate Snakemake's hashed Conda environment:

1. It builds the pinned environment from `workflow/envs/<tool>.yaml` in an explicit prefix, `REF_ROOT/.tool-envs/<tool>-<spec hash>`, reused when it exists. `conda`, `mamba` or `micromamba` is taken from `--conda-exe` or `PATH`.
2. It runs the tool's setup with `conda run -p PREFIX` into a fresh staging directory under `REF_ROOT/.staging`, under the per-resource lock, logging to `REF_ROOT/.logs`.
3. It validates the result against the registry patterns, writes a schema 2 `manifest.json` and publishes `REF_ROOT/<resource>/<version>/{data,manifest.json}` atomically.

The version label is `--version LABEL`, default `<pinned tool version>-setup<YYYYMMDD>` because upstream does not version these databases. An existing version directory or staging directory is never reused or overwritten: a ready resource is not upgraded in place, and a failed attempt stays for diagnosis, so retry with a new `--version`. `--dry-run` prints every path and command (environment creation, setup call, staging, destination, log) and changes nothing; it works on macOS and without conda. Real execution requires Linux x86_64. The environment solve and the tool's download are not exercised by this repository's tests on a real system; treat the first run as unverified until you have checked the result.

## Controller, environments and resources

Install the separate controller and executor as described in [environment specifications](../../workflow/envs/README.md). `pipeline.py prepare --config FILE` inspects the selected analysis requirements; `--execute` creates selected rule Conda environments. Neither operation downloads nor registers the scientific databases. Database acquisition and building use the manager or preparation DAG below, with the builder's declared environment and site-approved compute resources. An environment solve, a receipt and a real-tool smoke test establish different things.

## Automatic recipes

```bash
# Explicit download only; no analysis and no index construction.
python workflow/scripts/databases/manage.py fetch --registry resources/databases/registry.yaml --resource checkv --root /shared/references
# Decompress/index on your permitted compute allocation; build also fetches if the archive is absent.
python workflow/scripts/databases/manage.py build --registry resources/databases/registry.yaml --resource checkv --root /shared/references --threads 1
```

Downloads use HTTPS, temporary files and recorded source identity. Interrupted transfer can resume only with a compatible source identity or an expected checksum. Archives with traversal paths, links or special files are rejected. Failed preparation stays under `.staging`; it is not published as a ready version. An existing prepared version must still match its recorded content identity.

For scheduled preparation, create a separate YAML file with absolute `registry`, canonical `resource_root`, a **new, separate** `operation_root` for this invocation, and an explicit `resources` list. For example:

```yaml
registry: /data/preparation/registry.yaml
resource_root: /shared/references
operation_root: /data/preparation/attempt-001/operations
resources: [checkv]
```

Use:

```bash
snakemake -s /path/to/workflow/workflow/DatabaseSnakefile \
  --configfile /data/preparation/config.yaml --directory /data/preparation \
  --profile /data/profiles/slurm -n
```

Remove `-n` only for authorized execution. Use a fresh operation root for every invocation, including a retry or an existing-version reuse. The directory may have been created by `--directory` or environment setup; an existing operation receipt or log for a selected resource is refused on the outer invocation and never overwritten. Snakemake owns only the operation receipt and per-operation log there; the manager alone publishes the canonical resource data and complete manifest under `resource_root` after validation. A failed Snakemake job may remove its operation receipt but must not own the canonical manifest. Existing canonical versions are fully checked by the manager in the compute job before reuse; any pre-existing empty, unknown, incomplete or damaged version path is preserved and rejected rather than treated as ready or cleaned automatically. The resource manager does not itself submit jobs. Builders are named implementations (`diamond_protein`, `blast_nucleotide`, `hmmpress`); arbitrary shell commands from configuration are not executed. Reference preparation does not implicitly run during an analysis.

## What registration checks, and how runs re-check

Registration (`register`, `build`) reads the whole resource once. It rejects an HTML or error page saved as a data file, a truncated or non-gzip `.gz` (streamed to the end), a `.hmm` without the `HMMER3` header, a half-present `hmmpress` (`.h3f/.h3i/.h3m/.h3p`) or BLAST (`.nsq/.nin/.nhr`, `.psq/.pin/.phr`) index set, and a registry `hmmpress` builder output with no index. Errors name the file. A `.dmnd` is only checked as non-empty and not HTML (no magic check).

Record counts (FASTA records, TSV rows excluding the header, HMM models; plain files up to 1 GiB, any `.gz` that is streamed anyway) are computed and written to the receipt as `records_observed`; they are never typed by hand. A registry entry may add `min_records` (floor) or `expected_records` (exact), each `{file pattern: count}`, to catch a filtered or truncated library; registration fails when the computed total disagrees. `plan` prints these expectations.

The receipt also stores a size/mtime snapshot. At run start the controller compares only file list, sizes and mtimes (no bytes are read), and re-hashes just a file whose mtime moved. The receipt's content identity still enters the run identity. A same-size, same-mtime edit is not seen at run start; check explicitly with

```bash
python workflow/scripts/databases/manage.py verify --resource ID --receipt RECEIPT.json          # fast: sizes and mtimes
python workflow/scripts/databases/manage.py verify --resource ID --receipt RECEIPT.json --full   # re-hash every byte
```

`verify` also prints `records_observed`. Receipts written before this change have no snapshot and are fully re-hashed at run start until registered again.

## Existing resources

```bash
python workflow/scripts/databases/manage.py register \
  --registry /data/study-a/reference-registry.yaml --resource checkv \
  --source /shared/existing-checkv \
  --receipt /data/study-a/reference-receipts/checkv.json
```

For a `user-supplied` registry entry, pass `--version LABEL` (or, to keep a project-specific registry, copy it and set that entry's version). Registration reads the resource but writes its receipt outside it. Add `--write-config PROJECT_DATABASES_YAML` to have the path, version and receipt written into the project's database configuration; otherwise put them there yourself. For a file-based database such as a DIAMOND index, use the file itself; for a bundle use the directory.

The registry's listed files define minimum structural checks; a schema 2 directory receipt identifies every regular file by relative path and content hash, plus directory membership. Symlinks and special files inside resource directories are rejected rather than omitted. A file resource is identified as a single file. Registration and each execution identity check read the complete resource and may require substantial I/O, so schedule them under site policy and keep resources stable and read-only. Old schema 1 subset receipts cannot establish complete identity: register again to a new receipt path and keep the old receipt for provenance. Receipt paths are never overwritten. `--structure-only` has no content identity and is not adequate for execution or a reproducibility claim. A receipt does not claim a scientific smoke test or upstream authenticity. An official expected checksum, when present, is checked separately from locally computed hashes.

DRAM requires content-aware checks: a CONFIG with null channels or an empty description database is not complete. Do not repair shared resources in place or point a tool at an incompatible index type merely because it has a familiar database name.

## Updating and sharing

Prepare new versions in new directories. Existing projects keep their recorded versions. Database preparation uses a per-resource/version lock; a stale lock requires owner investigation, not automatic deletion. Analysis-time configuration, caches and custom host databases belong in run-specific or independently versioned locations. Test that tools do not mutate shared resources during analysis.

Keep required data legal to obtain. Official download links are sources, not redistribution permissions. Some resources require registration, license acceptance or acquisition by the user; the registry and documentation must make that prerequisite explicit.
