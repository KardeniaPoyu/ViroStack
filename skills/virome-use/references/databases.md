# Setting up databases

Read this when: `check` prints a `DATABASES:` block, `check` lists a database path in
`missing_paths`, or the user asks how to get a database.

You need:
- `CONFIG`, the project configuration, and its `databases.yaml` (named by `databases:` in `CONFIG`).
- `REF_ROOT`: a directory OUTSIDE the checkout with enough free disk, chosen by the user
  (for example `/data/references`). Shared references usually live there.
- The user's permission for every download, large build or tool setup, and for any licence or
  sign-in step. Sign-in and licence acceptance are done by the user, not by you.

What to expect per database and the costly mistakes from real installs: [database-install-guide](database-install-guide.md).
Background: [databases](../../../docs/usage/databases.md) (what registration checks, receipts,
scheduled preparation) and [resource acquisition](../../../docs/usage/resource-acquisition.md)
(per-resource routes). The registry `resources/databases/registry.yaml` owns versions and files.

## Steps

1. Run `check` and read stderr:

   ```bash
   python scripts/pipeline.py check --config CONFIG
   ```

   For each missing database there is a numbered block: name, `status`, `access`, `note` lines,
   one or more `$ python workflow/scripts/databases/manage.py ...` commands with your paths filled
   in, and a `docs:` link. The JSON on stdout has the same list under `database_guidance`.

2. Before running anything, ask: does the user already have this database on this machine?
   If yes, register the existing copy (step 3c). Do not download a second copy.

3. Run the commands printed for that block. Replace only the placeholders `REF_ROOT`,
   `/path/to/existing/...` and `LABEL`. The `access:` line tells you which kind it is:

   a. `automatic recipe` (for example `checkv`): review first, then build.

      ```bash
      python workflow/scripts/databases/manage.py plan --resource checkv --root REF_ROOT
      python workflow/scripts/databases/manage.py build --resource checkv --root REF_ROOT --threads 1 --write-config DATABASES_YAML
      ```

      `plan` shows version, source, destination and space estimate: tell the user these before `build`.
      `build` downloads if needed, unpacks, checks and writes a manifest. A build of a large archive
      belongs on a node where the site allows it.

   b. `tool setup` (for example `virsorter2`): always dry-run first. Needs Linux x86_64 and conda.

      ```bash
      python workflow/scripts/databases/manage.py tool-setup --resource virsorter2 --root REF_ROOT --dry-run
      python workflow/scripts/databases/manage.py tool-setup --resource virsorter2 --root REF_ROOT --write-config DATABASES_YAML
      ```

   c. `manual`, or tool setup "run by hand" (for example `vibrant`, `vibrant_models`, `dvf_models`):
      the user obtains the files as the `docs:` link says, then you register them.

      ```bash
      python workflow/scripts/databases/manage.py register --resource ID --source EXISTING_DIR --receipt RECEIPT.json --write-config DATABASES_YAML
      ```

      If the block says the registry version is `user-supplied`, add `--version LABEL`, where
      LABEL names the release the user really has (see
      [version labels](../../../docs/usage/resource-acquisition.md#version-labels-for-user-supplied-resources)).

4. `--write-config DATABASES_YAML` writes `path`, `version` and `manifest` into the project's
   `databases.yaml` for you. Do not hand-edit those three fields.

5. Rerun `check`. Repeat until no `DATABASES:` block remains and the exit code is 0.

## If you see

- `refusing` / an entry already names another path: the project points that database somewhere
  else. Ask the user. Only with their agreement add `--replace` (the old file is kept as `.bak`).
- `tool-setup` refuses because the version directory or staging directory exists: a previous
  attempt is kept for diagnosis. Do not delete it. Retry with a new `--version LABEL` or ask.
- `RES001` (path or version not configured): the database has no entry yet. Do step 3.
- `RES002` (path does not exist): the path in `databases.yaml` is wrong or the disk is not
  mounted on this machine. Check the path on the machine that runs the jobs.
- `RES003` (receipt missing or stale): register again with a NEW `--receipt` path. Receipts are
  never overwritten.
- `RES004` (content changed): the files no longer match their receipt. Ask the user: restore
  the original files, or register the changed database to a new receipt and start a NEW run.
  Never edit a receipt. Run start only compares file list, sizes and mtimes; to rule out a silent
  same-size edit run `manage.py verify --resource ID --receipt R --full`.
- A tool you disabled still appears: you do not need its database. Remove its entry from
  `databases.yaml` only if `check` no longer lists it.

`tool-setup` has not yet run the real `virsorter setup` download on a cluster; check its log
under `REF_ROOT/.logs` after the first run.
