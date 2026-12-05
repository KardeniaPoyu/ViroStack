---
description: "Where to get each resource the registry lists, and how to attach a resource to a project."
---
# Acquiring resources for selected modules

Where to get each resource the registry lists. The [registry](../../resources/databases/registry.yaml) owns IDs, file patterns and version labels; [databases](databases.md) explains registration and receipts; the [databases skill reference](../../skills/virome-use/references/databases.md) has the steps. Downloads and setup run after the user approves the resource, destination and disk cost.

Prepare resources outside the checkout, in separate versioned directories. Download where site policy allows; extract, build and index on compute allocations. Record the upstream release, source URL, checksum when provided, tool version and layout, and avoid `latest` for an existing analysis.

## How to attach a resource

For an independently prepared bundle, register the **actual data directory or file**; for a version that is not in the bundled registry, use a project copy of the registry (`--registry`) with the real version:

```bash
python workflow/scripts/databases/manage.py register \
  --registry /data/study/reference-registry.yaml --resource checkm2 \
  --source /data/references/checkm2/CheckM2_database/uniref100.KO.1.dmnd \
  --receipt /data/study/reference-receipts/checkm2.json \
  --write-config /data/study/configs/default/databases.yaml
```

The resulting `databases.yaml` entry:

```yaml
checkm2:
  path: /data/references/checkm2/CheckM2_database/uniref100.KO.1.dmnd
  version: actual-database-release
  manifest: /data/study/reference-receipts/checkm2.json
```

The `--source` shape matters: CheckM2 and GUNC use the actual `.dmnd` **file**; eggNOG, iPHoP and GTDB-Tk use their data **directories**. External indexes and executable-specific prefixes must match their module settings. A file input is hashed directly; a directory needs a matching receipt.

## Version labels for user-supplied resources

A `user-supplied` registry entry has no fixed release, so you choose the label that goes into the receipt and `databases.yaml`. It must be a short string of letters, digits, `.`, `_` and `-` that identifies what you actually have, so a later run can tell databases apart. Use the first of these that exists:

1. The release the provider publishes: `CheckM2_database` file date or Zenodo version, `kraken2` build name and date, GTDB release, FAPROTAX `1.2.x`, `refseq_viral` release number, `crispropendb` release.
2. The tool version plus the date you prepared or downloaded it, when the provider has no release number: `2.2.4-setup20261110` (this is what `tool-setup` uses for `virsorter2`), or `vibrant-1.2.1-models-20261110` for `vibrant_models`.
3. A date plus a short note for local builds: `kraken2-standard-20261110`.

Never use `latest`, `current` or a bare tool version that would also describe a different download. A different label means a different resource: register the new data to a new receipt and start a new run.

## Bundled automatic recipes

| Resource ID | Route and layout |
|---|---|
| `checkv` | The manager has an explicit CheckV v1.5 archive recipe. `fetch` downloads the archive; `build` extracts it and checks the registry's `genome_db` and `hmm_db` files. [CheckV data portal](https://portal.nersc.gov/CheckV/) |
| `genomad` | The manager has an explicit geNomAD v1.9 archive recipe with the listed metadata and model files. [geNomAD documentation](https://portal.nersc.gov/genomad/) |

They run only when invoked (`fetch`, `build` or [scheduled preparation](databases.md#scheduled-preparation)), never during an analysis. The registry has no upstream checksums for them yet.

## Official tool preparation or release packages

Prepare these with the tool's own setup, using the matching environment in `workflow/envs/` and that version's `--help`, then register the result.

### `virsorter2`

`python workflow/scripts/databases/manage.py tool-setup --resource virsorter2 --root REF_ROOT --write-config DB_YAML` does everything below in one scripted step (pinned environment in `REF_ROOT/.tool-envs`, setup into a new versioned directory, verification, receipt and `databases.yaml` entry; Linux x86_64 and conda required, `--dry-run` shows the plan). The manual route follows. Use the candidate `virsorter2` environment and select the database release compatible with that tool. The [VirSorter2 setup instructions](https://github.com/jiarong/VirSorter2#download-database-and-dependencies) document `virsorter setup -d /data/references/virsorter2 -j 4` and a manual archive route. Setup also records a tool configuration path; use an isolated writable environment/configuration and inspect its effects. Prepare in a new directory with `--skip-deps-install` (without it, setup solves VirSorter2's own unpinned environment into `conda_envs/` inside the database folder, which `register` refuses), keep `hmm/`, `group/` and `rbs/`, leave `.snakemake/` out, and bind that directory as `virsorter2`. ViroStack runs VirSorter2 with `--use-conda-off` in the pinned `virsorter2` environment, so an existing database folder that holds `conda_envs/` from an earlier setup is registered through a copy or hard-link view without it. Keep a previous failed directory for diagnosis.

### `vibrant` and `vibrant_models`

If the HMM database and models already exist on the machine, for example from an earlier run, skip the setup and download: register the existing directories with `manage.py register` (the registration records their checksums; nothing is fetched).

The [VIBRANT setup guide](https://github.com/AnantharamanLab/VIBRANT#installation) describes `download-db.sh` for its packaged installation and `VIBRANT_setup.py` for a source installation. Run the applicable setup only from an isolated, compatible installation, then bind its HMM database and model directory as separate resources with `manage.py register ... --write-config DB_YAML`; `tool-setup` does not support VIBRANT yet because its setup writes inside the installation. The current reference contract identifies the named uppercase HMMs and their `hmmpress` indexes. Confirm that a newly downloaded reference/model pair matches the VIBRANT 1.2.1 code before use.

### `eggnog`

The `eggnog` candidate environment pins eggNOG-mapper 2.1.9 and the registry identifies the 5.0.2 data line. The tool provides `download_eggnog_data.py` and a configurable `--data_dir`; see the [official releases](https://github.com/eggnogdb/eggnog-mapper/releases) and the installed version's help. Prepare a separate directory containing `eggnog.db` and `eggnog_proteins.dmnd`. Upstream also offers a newer major-version database, which is a different method; if the old download endpoints are gone, attach an existing 5.0.2 bundle.

### `iphop`

Use the `iphop` environment and select the explicit Jun 2025-compatible public bundle or another version only after compatibility review. The [maintainer's database directory](https://portal.nersc.gov/cfs/m342/iphop/db/) lists the Jun25 archive, split parts and MD5 files. Obtain the full archive **or** the complete matching split set, verify its published checksum and extract it separately; point `iphop` to the actual database root. For custom hosts, the project additionally needs the declared GTDB release, trees, manifests and compatibility evidence described in the [host module](../modules/README.md).

### `gtdb`

Use the `gtdbtk` environment with an explicit compatible [GTDB-Tk reference release](https://ecogenomics.github.io/GTDBTk/installing/index.html#gtdb-tk-reference-data). The candidate registry uses r232; upstream's compatibility table lists the relevant GTDB-Tk range and checksum. Obtain the release-specific full archive or all its split parts, verify the release checksum, extract to an external directory and register the actual data root containing `metadata`, `markers` and `msa`.

### `checkm2` and `gunc`

- **`checkm2`:** In the selected `checkm2` environment, upstream documents `checkm2 database --download --path /data/references/checkm2` and, in supported versions, `--no_write_json_db` to avoid rewriting the installation configuration. Review the installed command's help and version first. Register the resulting actual `.dmnd` **file** used by `--database_path`, not its parent directory. [CheckM2 database instructions](https://github.com/chklovski/CheckM2#database)
- **`gunc`:** In the selected `gunc` environment, upstream documents `gunc download_db /data/references/gunc/`; its documented default is the proGenomes 2.1 database. Record the actual source and version, and register the resulting `.dmnd` **file** passed to `--db_file`. Other GUNC databases are different references, not drop-in provenance substitutes. [GUNC installation](https://grp-bork.embl-community.io/gunc/installation.html)

### `metaphlan`, `humann_nucleotide` and `humann_protein`

For MetaPhlAn use the `metaphlan` or `humann` environment with the intended explicit index and external Bowtie2 database directory. Upstream documents the shape `metaphlan --install --index INDEX_NAME --bowtie2db /data/references/metaphlan`; replace `INDEX_NAME` with the selected, tool-compatible index. Register the directory containing its `.pkl` and complete `.bt2l` shards, and set `microbial_profiles.metaphlan_index` to the same index. The upstream default without `--index` tracks latest. [MetaPhlAn database setup](https://github.com/biobakery/MetaPhlAn/wiki/MetaPhlAn-4)

For HUMAnN use the `humann` environment and select compatible ChocoPhlAn and UniRef builds. Upstream exposes `humann_databases --available` and `humann_databases --download DATABASE BUILD INSTALL_LOCATION --update-config no`; confirm the exact selected build and installed version's help first. The `--update-config no` form avoids updating shared tool configuration. Register nucleotide and protein directories separately and retain the matching MetaPhlAn index; the registry expects `.ffn.gz` and `.dmnd` respectively. [HUMAnN database instructions](https://github.com/biobakery/humann#databases)

### `crispropendb`

The `crispr_host_prediction` module needs two things. First, a complete [CrisprOpenDB](https://github.com/edzuf/CrisprOpenDB) source checkout supplied by you (`crispr_host_prediction.cli` names its `CL_Interface.py`; the checkout must also contain `CrisprOpenDB/CrisprOpenDB_HostID.py` and `CrisprOpenDB/SpacersDB/CrisprOpenDB.py`). It is not bundled because its license is unclear. Every file in the directory holding `CL_Interface.py` becomes part of the run's source identity (`.git` and Python caches excepted), so keep the spacer database outside the checkout. Second, one registered database directory containing the upstream `CrisprOpenDB.sqlite` and a nucleotide BLAST index with prefix `SpacersDB` (`SpacersDB.nhr`, `.nin`, `.nsq`, or the multi-volume `SpacersDB.00.nsq` form with its alias file). The workflow does not build this index: create it separately, for example with `makeblastdb -in spacers.fasta -dbtype nucl -out SpacersDB` in the `blast` environment from the spacer FASTA belonging to the same SQLite release, and keep both in one directory. The registry checks only that the listed files are present and non-empty; the run additionally checks that the SQLite file has `ORGANISM`, `SPACER_TABLE` and `SPACER_ARRAY_LENGTH` (each a table or a view; the upstream release defines `SPACER_ARRAY_LENGTH` as a view) with the columns the upstream host query reads. Record the download date and source in the `databases.yaml` version label, because upstream has no release numbers. The SQLite file is never modified; the run links it into a private work directory (`work/crispr_host_prediction/CrisprOpenDB/SpacersDB/CrisprOpenDB.sqlite`), copies the checkout's Python files there with their relative paths and runs the copied `CL_Interface.py` from that directory. The database therefore resolves to the link whether the checkout opens it relative to the working directory, as upstream does, or relative to its own source files, as some locally patched checkouts do. `inputs.json` still records the original checkout files and their hashes, plus the copy's location. The run never writes into the checkout: if the tool creates, changes or removes a file there (`.git` and Python caches excepted), the job fails and names the files, because the checkout is part of the run's source identity.

## Existing resources or source confirmation required

| Resource ID | Acquisition and binding |
|---|---|
| `dvf_models` | The `models/` directory of the [DeepVirFinder PyTorch protocol](https://github.com/secdio/DeepVirFinder_protocol) at commit `6bc7895b9f0cb99c352ffa234caefd04b299dc61` (USC-RL v1.0, academic or non-commercial use only). The registry requires four direct-child `.pth` checkpoints and their matching `Y_pred`/`Y_true` pairs. Models in other formats, such as those of the original [DeepVirFinder project](https://github.com/jessieren/DeepVirFinder), are not confirmed to work with the PyTorch protocol's `dvf.py` (taken from the same clone, not bundled; see below). Steps: the `dvf_models` section below. |
| `faprotax` | Acquire the selected [FAPROTAX](http://www.zoology.ubc.ca/louca/FAPROTAX/) database under its own terms; register the directory containing `FAPROTAX.txt`. The bundled script is 1.3.7, which does not identify the database release. The adapter accepts a taxonomy TSV. |
| `phabox` | Obtain a reference bundle from the [PhaBOX project](https://github.com/KennthShang/PhaBOX) compatible with the chosen PhaBOX2 version, then register its data root. |
| `dramv` | Prepare or attach a compatible [DRAM](https://github.com/WrightonLabCSU/DRAM) configuration and referenced channels in an isolated environment; register the directory containing `CONFIG` and `description_db.sqlite`. DRAM resource types are not interchangeable. |
| `imgvr` | Obtain the chosen [IMG/VR](https://img.jgi.doe.gov/vr/) release using its access procedure. Prepare a nucleotide BLAST index, preserve all volumes and any alias, and set `imgvr_index_prefix` relative to its registered directory. Access terms are set by the portal. |
| `kofam_profiles`, `kofam_ko_list` | Obtain matching profiles and KO list from [KOfamKOALA](https://www.genome.jp/tools/kofamkoala/), register the profile directory and KO-list file separately, and record their release. |
| `kraken2` | Attach or prepare a versioned Kraken2 database following its [manual](https://github.com/DerrickWood/kraken2/wiki/Manual); register the directory containing `hash.k2d`, `opts.k2d` and `taxo.k2d`. Build reference composition is part of database identity. |
| `defensefinder` | Obtain a release of [defense-finder-models](https://github.com/mdmparis/defense-finder-models) compatible with the selected tool, retain model XML/HMM files and register the model root. |
| `amrfinderplus` | NCBI documents `amrfinder -u` for the latest database, but that default may write inside the tool installation and change over time. Use an isolated preparation location and select/register the actual compatible versioned database directory; consult the [AMRFinderPlus documentation](https://github.com/ncbi/amr/wiki/Running-AMRFinderPlus). |
| `vogdb`, `refseq_viral`, `functional_proteins` | Select a documented source/release, prepare the requested HMM or DIAMOND index in a separate resource location and record its sequence and index identity. See [VOGDB](https://vogdb.org/) and [NCBI RefSeq viral](https://ftp.ncbi.nlm.nih.gov/refseq/release/viral/). A viral DIAMOND index is not automatically a DRAM MMseqs database. |

`phrogs` appears in the registry as a resource description. Metadata normalization separately takes an explicit PHROGs annotation table and optional HHM directory; the PHROGs similarity search is not implemented and normalization does not produce hits. Bracken likewise has no migrated analysis rule.

### `dvf_models`

Needed when `viral_detection` runs DeepVirFinder (`deepvirfinder: true`, as in the
`reads-to-votu-abundance` recipe, which reproduces the source study's union of VIBRANT,
VirSorter2 and DeepVirFinder). Without the models, set `deepvirfinder: false`; `dvf_models` is
then not needed.

Source: the `models/` directory of <https://github.com/secdio/DeepVirFinder_protocol> at commit
`6bc7895b9f0cb99c352ffa234caefd04b299dc61` (DeepVirFinder PyTorch protocol, version 1.2; Mo et al.,
Current Protocols 2026, doi:10.1002/cpz1.70310). This source is recorded in the original project's
source snapshot (2026-07-12); the snapshot's files and that upstream commit had identical git blob
hashes when compared on 2026-11-11. The prediction script `dvf.py` of the same commit is not bundled
with the workflow: the run takes it from the same clone (next to `models/`, or the path in
`viral_detection.deepvirfinder_upstream`), checks its SHA-256, applies the workflow's two marked
changes and checks the result ([vendor README](../../workflow/scripts/vendor/deepvirfinder/README.md)).

Licence: USC-RL v1.0, academic or non-commercial use only
([full text](https://github.com/secdio/DeepVirFinder_protocol/blob/6bc7895b9f0cb99c352ffa234caefd04b299dc61/licence.md), `licence.md` of the pinned commit).

For an assistant helping a user:

1. Tell the user the licence and ask them to confirm their use is academic or non-commercial.
   Without that confirmation, stop and suggest `deepvirfinder: false`.
2. Ask whether they already have this `models/` directory (for example a shared copy on their
   group's cluster). If so, use that path and go to step 4.
3. Otherwise, with the user's go-ahead for the download, clone the upstream repository at the
   pinned commit into a directory outside this checkout (REF_ROOT). `models/` and `dvf.py` are used;
   keep them together as cloned. The files are stored as ordinary git files (not Git LFS); each
   `.pth` is 4,174,359 bytes. With a shared `models/` copy that has no `dvf.py` beside it, set
   `deepvirfinder_upstream` in the project's `viral_detection` settings to the `dvf.py` of this commit.

       git clone https://github.com/secdio/DeepVirFinder_protocol.git REF_ROOT/DeepVirFinder_protocol
       git -C REF_ROOT/DeepVirFinder_protocol checkout 6bc7895b9f0cb99c352ffa234caefd04b299dc61

   Use only this address and this commit. Do not guess other addresses, use another commit, or
   substitute models in another format.
4. Check the twelve files against the checksums shipped with the script (run from the
   workflow checkout; on macOS use `shasum -a 256 -c` instead of `sha256sum -c`). Every line must
   say `OK`; if not, stop and tell the user.

       (cd MODELS_DIR && sha256sum -c WORKFLOW_CHECKOUT/workflow/scripts/vendor/deepvirfinder/models.sha256)

5. Register the directory. `register` checks the four `.pth` checkpoints and their
   `Y_pred`/`Y_true` calibration files and refuses an incomplete bundle; do not create, rename or
   edit files to get past it.

       python workflow/scripts/databases/manage.py register --resource dvf_models \
         --source MODELS_DIR --receipt RECEIPT.json --write-config DATABASES_YAML

6. Record in the project's `PLAN.md`: the source (repository and commit, or the shared copy and
   where it came from), the licence (USC-RL v1.0) and the user's confirmation of non-commercial use.
7. Rerun `pipeline.py check --config CONFIG`.

### `silva_ssu`

Supply a versioned, gzipped SILVA SSU reference FASTA as an external file for optional eukaryotic 18S similarity, and register it under the manual `silva_ssu` entry. Select the release and terms at the [SILVA provider](https://www.arb-silva.de/); no automatic acquisition recipe is currently provided. Its taxonomy side table accompanies similarity hits and does not itself perform LCA classification.

## Additional IDs used by optional rules

The bundled registry does not currently provide entries for `vcontact3`, `envhogdb_mmseqs`, `ictv_tsv`, `resfinder` or `kegg_mapping`, nor arbitrary user-named functional databases. Supply a documented existing file where the rule accepts a file, or extend a **project copy** of the registry with the actual resource ID, fixed version, source and all necessary file patterns, then register it. For directory resources, a matching manifest is required. Relevant rule contracts are:

- `vcontact3`: the selected RefSeq 232 reference directory includes the configured `reference_parquet` and other native tool references. Upstream [vConTACT3 database documentation](https://vcontact3.readthedocs.io/en/latest/databases.html) lists v232 as compatible with tool versions 3.2.0 and above and describes `vcontact3 prepare_databases --get-version 232 --set-location /data/references/vcontact3`. Review the installed 3.2.4 help and the v232 source/checksum before authorized preparation; see `modules/gene_sharing/config.yaml`.
- `envhogdb_mmseqs`: the [authors’ EnVhogDB profiles record](https://zenodo.org/records/17086059) offers an MMseqs archive with an upstream checksum. After authorized acquisition and extraction, bind the actual profile database prefix with its matching `.dbtype` and associated files; it is not an ordinary HMMER database. Confirm the profile release, full bundle and compatible MMseqs version before registration.
- `ictv_tsv`: supply a separately converted ICTV metadata TSV and explicit join keys; this is a metadata join, not sequence classification. See the [ICTV virus metadata resource](https://ictv.global/).
- `resfinder`: supply a complete nucleotide BLAST index under the configured database directory and prefix. Consult [ResFinder](https://bitbucket.org/genomicepidemiology/resfinder_db/); verify source and terms for the selected version.
- `kegg_mapping`: the helper expects `ko_to_pathway.tsv`, `ko_to_module.tsv`, `ko_to_brite.tsv`, and corresponding `pathway_list.tsv`, `module_list.tsv`, `brite_list.tsv` in the registered directory. These mappings are not provided by KOfam profiles. Build them from a permitted, versioned source.

A registry entry is not permission to redistribute a resource. Credentials and session cookies never go into the registry, project configuration or checkout.
