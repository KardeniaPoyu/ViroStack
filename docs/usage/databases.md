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

## Existing resources

```bash
python workflow/scripts/databases/manage.py register \
  --registry /data/study-a/reference-registry.yaml --resource checkv \
  --source /shared/existing-checkv \
  --receipt /data/study-a/reference-receipts/checkv.json
```

For a `user-supplied` registry entry, first copy the registry into the project and set that entry’s version to the actual verified release. Registration reads the resource but writes its receipt outside it. Put the actual data path, version and receipt path in the project's database configuration. For a file-based database such as a DIAMOND index, use the file itself; for a bundle use the directory.

The registry's listed files define minimum structural checks; a schema 2 directory receipt identifies every regular file by relative path and content hash, plus directory membership. Symlinks and special files inside resource directories are rejected rather than omitted. A file resource is identified as a single file. Registration and each execution identity check read the complete resource and may require substantial I/O, so schedule them under site policy and keep resources stable and read-only. Old schema 1 subset receipts cannot establish complete identity: register again to a new receipt path and keep the old receipt for provenance. Receipt paths are never overwritten. `--structure-only` has no content identity and is not adequate for execution or a reproducibility claim. A receipt does not claim a scientific smoke test or upstream authenticity. An official expected checksum, when present, is checked separately from locally computed hashes.

DRAM requires content-aware checks: a CONFIG with null channels or an empty description database is not complete. Do not repair shared resources in place or point a tool at an incompatible index type merely because it has a familiar database name.

## Updating and sharing

Prepare new versions in new directories. Existing projects keep their recorded versions. Database preparation uses a per-resource/version lock; a stale lock requires owner investigation, not automatic deletion. Analysis-time configuration, caches and custom host databases belong in run-specific or independently versioned locations. Test that tools do not mutate shared resources during analysis.

Keep required data legal to obtain. Official download links are sources, not redistribution permissions. Some resources require registration, license acceptance or acquisition by the user; the registry and documentation must make that prerequisite explicit.
