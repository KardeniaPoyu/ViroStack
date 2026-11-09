# Preparing and attaching reference resources

Resources are separate from the code and user projects. Inspect the [registry](../../resources/databases/registry.yaml); each entry declares its version, official source, access mode and required files. `user-supplied` entries are templates: copy the registry into the project and replace that label with the actual release before registration.

The current automatic archive recipes cover CheckV and geNomad. Other resources have explicit manual/existing-resource routes while tool-specific builders are validated. This is not a claim that the complete database collection is automatically installable today.

## Inspect first

```bash
python workflow/scripts/databases/manage.py list --registry resources/databases/registry.yaml
python workflow/scripts/databases/manage.py plan --registry resources/databases/registry.yaml --resource checkv --root /shared/references
```

Unknown space requirements are reported as unknown. Do not substitute an arbitrary small estimate. Review acquisition permissions and disk capacity before downloading. The code stores no login credentials.

## Automatic recipes

```bash
# Explicit download only; no analysis and no index construction.
python workflow/scripts/databases/manage.py fetch --registry resources/databases/registry.yaml --resource checkv --root /shared/references
# Run decompression/index construction using your permitted compute allocation.
python workflow/scripts/databases/manage.py build --registry resources/databases/registry.yaml --resource checkv --root /shared/references --threads 1
```

Downloads use HTTPS, temporary files and recorded source identity. Interrupted transfer can resume only with a compatible source identity or an expected checksum. Archives with traversal paths, links or special files are rejected. Failed preparation stays under `.staging`; it is not published as a ready version. An existing prepared version must still match its recorded content identity.

For scheduled preparation, create a separate YAML file with absolute `registry`, `resource_root`, and an explicit `resources` list. Use:

```bash
snakemake -s /path/to/workflow/workflow/DatabaseSnakefile \
  --configfile /data/preparation/config.yaml --directory /data/preparation \
  --profile /data/profiles/slurm -n
```

Remove `-n` only for authorized execution. The resource manager does not itself submit jobs. Builders are named implementations (`diamond_protein`, `blast_nucleotide`, `hmmpress`); arbitrary shell commands from configuration are not executed. Reference preparation does not implicitly run during an analysis.

## Existing resources

```bash
python workflow/scripts/databases/manage.py register \
  --registry /data/study-a/reference-registry.yaml --resource checkv \
  --source /shared/existing-checkv \
  --receipt /data/study-a/reference-receipts/checkv.json
```

Registration reads the resource but writes its receipt outside it. Put the actual data path, version and receipt path in the project's database configuration. For a file-based database such as a DIAMOND index, use the file itself; for a bundle use the directory.

Required-file checks and hashes cover the registry's listed files, not every undeclared file in a directory. Receipts state this scope. `--structure-only` has no content identity and is not adequate for a reproducibility claim. A receipt does not claim a scientific smoke test or upstream authenticity. An official expected checksum, when present, is checked separately from locally computed hashes.

DRAM requires content-aware checks: a CONFIG with null channels or an empty description database is not complete. Do not repair shared resources in place or point a tool at an incompatible index type merely because it has a familiar database name.

## Updating and sharing

Prepare new versions in new directories. Existing projects keep their recorded versions. Database preparation uses a per-resource/version lock; a stale lock requires owner investigation, not automatic deletion. Analysis-time configuration, caches and custom host databases belong in run-specific or independently versioned locations. Test that tools do not mutate shared resources during analysis.

Keep required data legal to obtain. Official download links are sources, not redistribution permissions. Some resources require registration, license acceptance or acquisition by the user; the registry and documentation must make that prerequisite explicit.
