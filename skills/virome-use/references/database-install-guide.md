# Database install guide

Read this when: databases must be installed for the first time, a database install failed or
looks odd, or the network is slow. The step-by-step commands are in [databases](databases.md);
this page says what to expect for each database and which mistakes cost the most time before.

You need: the database root (`paths.databases` in `PROJECT/site.yaml`, the same directory you pass
as `--root`), the user's go-ahead for each download, and `check --config CONFIG` output, which
lists only the databases the selected modules need.

## One root, one source of truth

- Every database lives at `ROOT/NAME/VERSION/`. `manage.py build`, `tool-setup` and `register`
  write there (or record where an existing copy is) and check the content.
- `--write-config` writes the path into the project's `databases.yaml`. Nobody types paths there.
  A beautifully organised folder tree that the configuration does not point at is useless;
  registering is what connects the two.
- `doctor --project PROJECT` lists what is prepared under the root; `check` confirms every path a
  run needs. Run both after each install.

## The core databases

| Database | Needed by | How | Hosted at (outside mainland China) | Watch for |
|---|---|---|---|---|
| `checkv` | viral_quality, catalog_quality | automatic: `manage.py build` | NERSC portal | truncated archive (checked) |
| `genomad` | viral_annotation, contamination_flags | automatic: `manage.py build` | NERSC portal | truncated archive (checked) |
| `virsorter2` | viral_detection | `manage.py tool-setup` | the tool's own download | run the dry-run first |
| `vibrant`, `vibrant_models` | viral_detection | tool's own setup, then `register` | GitHub, VIBRANT site | a finished-looking setup with no HMM files |
| `dvf_models` | viral_detection (DeepVirFinder) | `models/` of the pinned upstream commit, then `register`; see [DeepVirFinder models](#deepvirfinder-models) | GitHub (`secdio/DeepVirFinder_protocol`) | non-commercial licence; checksums |
| `phabox` | PhaBOX via viral_annotation or in the standalone module's native mode | PhaBOX bundle, then `register` | PhaBOX project | bundle must match the PhaBOX version |
| `dramv` | viral_annotation, amg_evidence | DRAM setup in its environment, then `register` | several (KEGG not included) | null entries in `CONFIG`, empty description tables |
| `eggnog` | viral_annotation, functional panels | `download_eggnog_data.py`, then `register` | eggNOG servers (Europe) | both `eggnog.db` and the DIAMOND file |
| `iphop` | host_prediction | iPHoP bundle (split parts), then `register` | NERSC portal | all parts joined before unpacking |
| `gtdb` | mag_catalog taxonomy, host trees | GTDB-Tk reference data, then `register` | GTDB (Australia) | the release must match the GTDB-Tk version |
| `checkm2`, `gunc` | mag_quality | the tool's download command, then `register` the `.dmnd` file | the tools' download sources | register the file, not its folder |
| `imgvr` | reference_comparison, annotation | IMG/VR access procedure, then a BLAST index | JGI (sign-in) | keep every index volume |

Per-database details and exact upstream commands: [resource acquisition](../../../docs/usage/resource-acquisition.md).

## DeepVirFinder models

The recipe runs VIBRANT, VirSorter2 and DeepVirFinder (the source study's union). DeepVirFinder
needs `dvf_models`: the `models/` directory of `https://github.com/secdio/DeepVirFinder_protocol`
at commit `6bc7895b9f0cb99c352ffa234caefd04b299dc61`, licensed USC-RL v1.0 (academic or
non-commercial use only).

- Before anything else, tell the user the licence and ask them to confirm their use is academic
  or non-commercial. If they cannot, set `deepvirfinder: false` in the config; `dvf_models` is
  then not needed. Do not hold up the other databases for this one.
- Ask whether they already have the `models/` directory (for example on their group's cluster).
  Otherwise clone the pinned commit, only after the user agrees to the download. Use exactly the
  commands in [resource acquisition](../../../docs/usage/resource-acquisition.md#dvf_models).
- Never use another address or commit, and never substitute models in another format (such as
  the original DeepVirFinder repository's).
- Check the files: inside the models directory run
  `sha256sum -c WORKFLOW_CHECKOUT/workflow/scripts/vendor/deepvirfinder/models.sha256` (macOS:
  `shasum -a 256 -c`), where WORKFLOW_CHECKOUT is this checkout's absolute path; every line must say `OK`.
- Keep `dvf.py` of the same clone next to `models/`: the workflow does not bundle it and checks and
  patches that copy before each run. With a shared `models/` copy that has no `dvf.py` beside it, set
  `deepvirfinder_upstream` (in the project's `viral_detection` settings) to the `dvf.py` of the commit.
- Register with `manage.py register --resource dvf_models --source MODELS_DIR --receipt
  RECEIPT.json --write-config DATABASES_YAML`. If it refuses, tell the user what it said; do not
  create, rename or edit files to get past it.
- Write the source, the licence and the user's confirmation into the project's `PLAN.md`.

## Lessons from real installs

1. **"Setup finished" is not "installed".** A setup script exited successfully and left a 4 MB
   database with no HMM files; a server returned an HTML error page that was saved as data; an
   archive was cut off mid-download. Registration catches these (web pages, broken gzip, missing
   files and indexes). Never write a receipt or a `databases.yaml` entry by hand to get past it.
2. **Run setups in a plain, non-login shell.** `bash -l` reloads `~/.bashrc`, puts the base Conda
   environment first and makes the tool's own checks fail quietly. `tool-setup` handles this; for
   a manual setup use `conda run -p ENV_PREFIX --no-capture-output bash -c "..."`.
3. **DRAM-v can be half-built.** After a crashed setup, `CONFIG` listed some databases as `null`
   and the description tables were empty; AMG calls changed without any error. Before
   registering, open `CONFIG` (no database entry may be `null`) and ask the user to confirm the
   DRAM setup log ended without errors.
4. **Indexes are part of the database.** HMM files need `hmmpress` (`.h3f .h3i .h3m .h3p`); BLAST and
   DIAMOND databases are registered by the prefix the tool expects. Keep one naming per index.
5. **Compute nodes often have no internet** (seen on one site; check yours). Download where the site allows it (the choices are in [transferring-data](transferring-data.md)),
   inside `tmux`, with resume (`wget -c`, see [transferring-data](transferring-data.md)). Unpacking,
   indexing and building belong on a compute node (`manage.py` scheduled preparation).
6. **Node-local `/tmp` is small.** Point `TMPDIR` at scratch space for builds; a full `/tmp` broke
   a multi-day run on one site.
7. **Versions that must agree.** GTDB release with the GTDB-Tk version; the iPHoP bundle with the
   GTDB release used for custom host trees; the PhaBOX bundle with PhaBOX. Record the version you
   really have (`--version LABEL`); never round it.
8. **Shared roots are read-only.** Only the person who installs writes to `ROOT`; a new version goes
   into a new folder, existing versions are never edited in place. Check the permissions really
   are read-only for others (`ls -ld ROOT/NAME/VERSION`).

## Slow or blocked downloads (mainland China)

All of these are hosted abroad; expect slow or interrupted transfers.
- Resume instead of restart: `wget -c URL`, or `aria2c -c -x 4 URL` when installed.
- If the cluster cannot reach a host, download on a machine that can, verify the checksum there,
  move it with `rsync -avP` in `tmux`, then `register` the copy on the cluster.
- Ask whether the site provides a proxy or a data-transfer node before trying workarounds.
