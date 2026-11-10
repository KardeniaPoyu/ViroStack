# Acquiring resources for selected modules

Use this guide with the [preparation and registration instructions](databases.md) and the machine-readable [resource registry](../../resources/databases/registry.yaml). The registry is authoritative for this checkout's resource IDs, file patterns and candidate version labels. This page describes routes, not a claim that a resource has been installed, licensed for redistribution, or tested with a selected tool. Commands below are examples to review; execute downloads or setup only after the user has authorized the particular resource, destination and resource cost.

Prepare resources outside the source checkout, in separate versioned directories. Download only on a host and in a session permitted by local policy; schedule extraction, database building and large computational tasks under the site's allocation rules. Capture the upstream release, source URL, checksum when provided, tool version and layout. Pin a `user-supplied` registry version with `--version LABEL` at registration (or in a copy of the registry); see [version labels](#version-labels-for-user-supplied-resources). Avoid `latest` for an existing analysis. Review actual upstream terms; an unknown license is not itself proof that access requires a special license.

## How to attach a resource

From this checkout, inspect the selected ID and its current patterns:

```bash
python workflow/scripts/databases/manage.py list --registry resources/databases/registry.yaml
python workflow/scripts/databases/manage.py plan --registry resources/databases/registry.yaml \
  --resource checkv --root /data/references
```

For an independently prepared bundle, copy the registry to your project, set the real version for that ID, and register the **actual data directory or file** after preparation:

```bash
python workflow/scripts/databases/manage.py register \
  --registry /data/study/reference-registry.yaml --resource checkm2 \
  --source /data/references/checkm2/CheckM2_database/uniref100.KO.1.dmnd \
  --receipt /data/study/reference-receipts/checkm2.json
```

Put the exact same absolute path, actual version and, for directories, receipt path under the resource ID in the project `databases.yaml`. For example:

```yaml
checkm2:
  path: /data/references/checkm2/CheckM2_database/uniref100.KO.1.dmnd
  version: actual-database-release
  manifest: /data/study/reference-receipts/checkm2.json
```

The `--source` shape matters: CheckM2 and GUNC analysis use the actual `.dmnd` **file**; eggNOG, iPHoP and GTDB-Tk use their data **directories**. External indexes and executable-specific prefixes must match their module settings. A file input is hashed directly; a directory requires a matching registered receipt for execution. Registration checks the listed patterns and hashes, not full scientific validity or upstream authenticity. For a version not in the bundled registry, retain a project-specific registry and give it truthful version, pattern and provenance entries; do not claim an unrelated release is compatible.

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

These two are implemented automatic recipes, not automatic actions during analysis. See [database preparation](databases.md) for the exact `fetch`, `build` and scheduled preparation entrypoints. The registry currently does not declare upstream checksums for them; a local archive hash does not by itself verify upstream authenticity.

## Official tool preparation or release packages

These are **manual routes from the workflow's point of view**: prepare the asset separately, then register it. Use the corresponding environment in `workflow/envs/`; those files are candidates and do not prove a successful installation. Check the tool's own help for the selected version before running its setup. Commands which download, extract or index must be explicitly authorized and do not change the workflow's pinned method.

### `virsorter2`

`python workflow/scripts/databases/manage.py tool-setup --resource virsorter2 --root REF_ROOT --write-config DB_YAML` does everything below in one scripted step (pinned environment in `REF_ROOT/.tool-envs`, setup into a new versioned directory, verification, receipt and `databases.yaml` entry; Linux x86_64 and conda required, `--dry-run` shows the plan). The manual route follows. Use the candidate `virsorter2` environment and select the database release compatible with that tool. The [VirSorter2 setup instructions](https://github.com/jiarong/VirSorter2#download-database-and-dependencies) document `virsorter setup -d /data/references/virsorter2 -j 4` and a manual archive route. Setup also records a tool configuration path; use an isolated writable environment/configuration and inspect its effects. Prepare in a new directory, retain its complete HMM/model structure and bind that directory as `virsorter2`. Do not remove a previous failed directory merely because the upstream example does so.

### `vibrant` and `vibrant_models`

The [VIBRANT setup guide](https://github.com/AnantharamanLab/VIBRANT#installation) describes `download-db.sh` for its packaged installation and `VIBRANT_setup.py` for a source installation. Run the applicable setup only from an isolated, compatible installation, then bind its HMM database and model directory as separate resources with `manage.py register ... --write-config DB_YAML`; `tool-setup` does not support VIBRANT yet because its setup writes inside the installation. The current reference contract identifies the named uppercase HMMs and their `hmmpress` indexes. The candidate VIBRANT 1.2.1 code and the reference label in the registry do **not** prove that a newly downloaded reference/model combination matches a historical installation; confirm the pairing and identity before use.

### `eggnog`

The `eggnog` candidate environment pins eggNOG-mapper 2.1.9 and the registry identifies the 5.0.2 data line. The tool provides `download_eggnog_data.py` and a configurable `--data_dir`; see the [official releases](https://github.com/eggnogdb/eggnog-mapper/releases) and the installed version's help. Prepare a separate directory containing `eggnog.db` and `eggnog_proteins.dmnd`. Current upstream documentation also describes a newer major-version database: do not substitute it for the pinned v2 data. Availability of the old downloader endpoints and exact compatibility must be checked; if unavailable, attach a verified existing 5.0.2 bundle rather than silently upgrading.

### `iphop`

Use the `iphop` environment and select the explicit Jun 2025-compatible public bundle or another version only after compatibility review. The [maintainer's database directory](https://portal.nersc.gov/cfs/m342/iphop/db/) lists the Jun25 archive, split parts and MD5 files. Obtain the full archive **or** the complete matching split set, verify its published checksum and extract it separately; point `iphop` to the actual database root. Do not use the moving `latest` alias as a substitute for a recorded release. For custom hosts, the project additionally needs the declared GTDB release, trees, manifests and compatibility evidence described in the [host module](../modules/README.md).

### `gtdb`

Use the `gtdbtk` environment with an explicit compatible [GTDB-Tk reference release](https://ecogenomics.github.io/GTDBTk/installing/index.html#gtdb-tk-reference-data). The candidate registry uses r232; upstream's compatibility table lists the relevant GTDB-Tk range and checksum. Obtain the release-specific full archive or all its split parts, verify the release checksum, extract to an external directory and register the actual data root containing `metadata`, `markers` and `msa`. The workflow supplies the configured data directory; do not infer iPHoP compatibility merely from both directories existing.

### `checkm2` and `gunc`

- **`checkm2`:** In the selected `checkm2` environment, upstream documents `checkm2 database --download --path /data/references/checkm2` and, in supported versions, `--no_write_json_db` to avoid rewriting the installation configuration. Review the installed command's help and version first. Register the resulting actual `.dmnd` **file** used by `--database_path`, not its parent directory. [CheckM2 database instructions](https://github.com/chklovski/CheckM2#database)
- **`gunc`:** In the selected `gunc` environment, upstream documents `gunc download_db /data/references/gunc/`; its documented default is the proGenomes 2.1 database. Record the actual source and version, and register the resulting `.dmnd` **file** passed to `--db_file`. Other GUNC databases are different references, not drop-in provenance substitutes. [GUNC installation](https://grp-bork.embl-community.io/gunc/installation.html)

### `metaphlan`, `humann_nucleotide` and `humann_protein`

For MetaPhlAn use the `metaphlan` or `humann` environment with the intended explicit index and external Bowtie2 database directory. Upstream documents the shape `metaphlan --install --index INDEX_NAME --bowtie2db /data/references/metaphlan`; replace `INDEX_NAME` with the selected, tool-compatible index. Register the directory containing its `.pkl` and complete `.bt2l` shards, and set `microbial_profiles.metaphlan_index` to the same index. The upstream default without `--index` tracks latest. [MetaPhlAn database setup](https://github.com/biobakery/MetaPhlAn/wiki/MetaPhlAn-4)

For HUMAnN use the `humann` environment and select compatible ChocoPhlAn and UniRef builds. Upstream exposes `humann_databases --available` and `humann_databases --download DATABASE BUILD INSTALL_LOCATION --update-config no`; confirm the exact selected build and installed version's help first. The `--update-config no` form avoids updating shared tool configuration. Register nucleotide and protein directories separately and retain the matching MetaPhlAn index; the registry expects `.ffn.gz` and `.dmnd` respectively. [HUMAnN database instructions](https://github.com/biobakery/humann#databases)

### `crispropendb`

The `crispr_host_prediction` module needs two things. First, a complete [CrisprOpenDB](https://github.com/edzuf/CrisprOpenDB) source checkout supplied by you (`crispr_host_prediction.cli` names its `CL_Interface.py`; the checkout must also contain `CrisprOpenDB/CrisprOpenDB_HostID.py` and `CrisprOpenDB/SpacersDB/CrisprOpenDB.py`). It is not bundled because its license has not been verified. Every file in the directory holding `CL_Interface.py` becomes part of the run's source identity (`.git` and Python caches excepted), so keep the spacer database outside the checkout. Second, one registered database directory containing the upstream `CrisprOpenDB.sqlite` and a nucleotide BLAST index with prefix `SpacersDB` (`SpacersDB.nhr`, `.nin`, `.nsq`, or the multi-volume `SpacersDB.00.nsq` form with its alias file). The workflow does not build this index: create it separately, for example with `makeblastdb -in spacers.fasta -dbtype nucl -out SpacersDB` in the `blast` environment from the spacer FASTA belonging to the same SQLite release, and keep both in one directory. The registry checks only that the listed files are present and non-empty; the run additionally checks that the SQLite file has the `ORGANISM`, `SPACER_TABLE` and `SPACER_ARRAY_LENGTH` tables. Record the download date and source in the `databases.yaml` version label, because upstream has no release numbers. The SQLite file is never modified; the run links it into a private work directory.

## Existing resources or source confirmation required

| Resource ID | Acquisition and binding |
|---|---|
| `dvf_models` | Use a verified model/calibration bundle for the bundled PyTorch protocol; the public [DeepVirFinder project](https://github.com/jessieren/DeepVirFinder) does not by itself establish the origin or compatibility of this particular protocol. The registry requires four direct-child `.pth` checkpoints and their matching `Y_pred`/`Y_true` pairs. Models and calibration values are external. Exact compatible bundle source and licensing remain to be confirmed. |
| `faprotax` | Acquire the selected [FAPROTAX](http://www.zoology.ubc.ca/louca/FAPROTAX/) database under its own terms; register the directory containing `FAPROTAX.txt`. The bundled script is 1.3.7, which does not identify the database release. The adapter accepts a taxonomy TSV. |
| `phabox` | Obtain a reference bundle from the [PhaBOX project](https://github.com/KennthShang/PhaBOX) compatible with the chosen PhaBOX2 version, then register its data root. Bundled file-pattern checks do not establish model compatibility. |
| `dramv` | Prepare or attach a compatible [DRAM](https://github.com/WrightonLabCSU/DRAM) configuration and referenced channels in an isolated environment; register the directory containing `CONFIG` and `description_db.sqlite`. Different DRAM resource types are not interchangeable merely by renaming them. Acquisition URLs, external channel terms and exact version compatibility require separate confirmation. |
| `imgvr` | Obtain the chosen [IMG/VR](https://img.jgi.doe.gov/vr/) release using its access procedure. Prepare a nucleotide BLAST index, preserve all volumes and any alias, and set `imgvr_index_prefix` relative to its registered directory. Account requirements and release-specific terms must be checked at the portal; do not assume public redistribution rights. |
| `kofam_profiles`, `kofam_ko_list` | Obtain matching profiles and KO list from [KOfamKOALA](https://www.genome.jp/tools/kofamkoala/), register the profile directory and KO-list file separately, and record their release. The license or availability of related KEGG resources depends on the actual resource; check upstream terms. |
| `kraken2` | Attach or prepare a versioned Kraken2 database following its [manual](https://github.com/DerrickWood/kraken2/wiki/Manual); register the directory containing `hash.k2d`, `opts.k2d` and `taxo.k2d`. Build reference composition is part of database identity. |
| `defensefinder` | Obtain a release of [defense-finder-models](https://github.com/mdmparis/defense-finder-models) compatible with the selected tool, retain model XML/HMM files and register the model root. |
| `amrfinderplus` | NCBI documents `amrfinder -u` for the latest database, but that default may write inside the tool installation and change over time. Use an isolated preparation location and select/register the actual compatible versioned database directory; consult the [AMRFinderPlus documentation](https://github.com/ncbi/amr/wiki/Running-AMRFinderPlus). |
| `vogdb`, `refseq_viral`, `functional_proteins` | Select a documented source/release, prepare the requested HMM or DIAMOND index in a separate resource location and record its sequence and index identity. See [VOGDB](https://vogdb.org/) and [NCBI RefSeq viral](https://ftp.ncbi.nlm.nih.gov/refseq/release/viral/). A viral DIAMOND index is not automatically a DRAM MMseqs database. |

`phrogs` appears in the registry as a resource description. Metadata normalization separately takes an explicit PHROGs annotation table and optional HHM directory; the PHROGs similarity search is not implemented and normalization does not produce hits. Bracken likewise has no migrated analysis rule.

### `silva_ssu`

Supply a versioned, gzipped SILVA SSU reference FASTA as an external file for optional eukaryotic 18S similarity, and register it under the manual `silva_ssu` entry. Select the release and terms at the [SILVA provider](https://www.arb-silva.de/); no automatic acquisition recipe is currently provided. Its taxonomy side table accompanies similarity hits and does not itself perform LCA classification.

## Additional IDs used by optional rules

The bundled registry does not currently provide entries for `vcontact3`, `envhogdb_mmseqs`, `ictv_tsv`, `resfinder` or `kegg_mapping`, nor arbitrary user-named functional databases. Do not treat their absence as a successful registration or assume the workflow manager prepares them. Supply a documented existing file where the rule accepts a file, or extend a **project copy** of the registry with the actual resource ID, fixed version, source and all necessary file patterns, then register it. For directory resources, a matching manifest is required. Relevant rule contracts are:

- `vcontact3`: the selected RefSeq 232 reference directory includes the configured `reference_parquet` and other native tool references. Upstream [vConTACT3 database documentation](https://vcontact3.readthedocs.io/en/latest/databases.html) lists v232 as compatible with tool versions 3.2.0 and above and describes `vcontact3 prepare_databases --get-version 232 --set-location /data/references/vcontact3`. Review the installed 3.2.4 help and the v232 source/checksum before authorized preparation; see `config/modules/gene_sharing.yaml`. The complete set of files needed by this integration still needs confirmation.
- `envhogdb_mmseqs`: the [authors’ EnVhogDB profiles record](https://zenodo.org/records/17086059) offers an MMseqs archive with an upstream checksum. After authorized acquisition and extraction, bind the actual profile database prefix with its matching `.dbtype` and associated files; it is not an ordinary HMMER database. Confirm the profile release, full bundle and compatible MMseqs version before registration.
- `ictv_tsv`: supply a separately converted ICTV metadata TSV and explicit join keys; this is a metadata join, not sequence classification. See the [ICTV virus metadata resource](https://ictv.global/).
- `resfinder`: supply a complete nucleotide BLAST index under the configured database directory and prefix. Consult [ResFinder](https://bitbucket.org/genomicepidemiology/resfinder_db/); verify source and terms for the selected version.
- `kegg_mapping`: the helper expects `ko_to_pathway.tsv`, `ko_to_module.tsv`, `ko_to_brite.tsv`, and corresponding `pathway_list.tsv`, `module_list.tsv`, `brite_list.tsv` in the registered directory. These mappings are not provided by KOfam profiles. Establish a permitted, versioned source and all required fields before building them; no bundled automatic recipe is asserted.

The presence of any registry item or guide entry is not permission to download, publish or redistribute its contents. Do not place credentials or session cookies in the registry, project configuration or source checkout.
