---
description: "Use these tables for downstream analysis; everything else under RUN/results/ is evidence, audit or intermediate output."
---
# Data dictionary of the main result tables

The product contracts describe the inputs and outputs that modules declare. The compatibility
appendix gives the filenames and columns used by existing result tables.

<!-- BEGIN GENERATED PRODUCT CONTRACTS -->

## Product contracts

Nullable TSV fields can use an empty cell or `NA`. Nullable JSON fields can use `null`.

### `abundance_set@1`

One coherent abundance strategy with four matrices. The sample axis and representative axis are shared across all matrices. A value of zero is an observed numeric zero.

Format is `bundle`.

The manifest contains `metadata` and `files`. Each file path is relative to the manifest.

| Field | Type | Unit | Required | Nullable | Constraints | Meaning |
| --- | --- | --- | --- | --- | --- | --- |
| `policy` | `string` | label | yes | no |  | Selected abundance strategy and source policy. |
| `sample_ids` | `string_list` | identifier | yes | no |  | Ordered unique sample identifiers. The order is the matrix column order. |
| `file_sha256` | `object` | sha256 | yes | no |  | Lowercase hexadecimal SHA-256 of each member file's bytes, keyed by counts, tpm, rpkm, and mean_depth. |

Matrix columns follow the order of `sample_ids`.

All matrices share the same ordered row identifiers.

Member file digests are recorded in `file_sha256`.

#### `counts`

Mapped read counts with the bundle's chosen filter and counting policy.

Format is `matrix`.

`vOTU` references `votu` in `votu_catalog@1` member `representatives`.

The row identifier is `vOTU`. Matrix cells contain `number` values in read.

Matrix value constraints are minimum 0.

#### `mean_depth`

Mean aligned read depth across reference bases under the chosen policy.

Format is `matrix`.

`vOTU` references `votu` in `votu_catalog@1` member `representatives`.

The row identifier is `vOTU`. Matrix cells contain `number` values in read_depth.

Matrix value constraints are minimum 0.

#### `rpkm`

Reads per kilobase per million mapped reads under the chosen policy.

Format is `matrix`.

`vOTU` references `votu` in `votu_catalog@1` member `representatives`.

The row identifier is `vOTU`. Matrix cells contain `number` values in RPKM.

Matrix value constraints are minimum 0.

#### `tpm`

Transcripts per million under the bundle's chosen policy.

Format is `matrix`.

`vOTU` references `votu` in `votu_catalog@1` member `representatives`.

The row identifier is `vOTU`. Matrix cells contain `number` values in TPM.

Matrix value constraints are minimum 0.

### `gene_annotations@1`

One row per annotated gene in an annotation product. Coordinates refer to the named representative's one-based inclusive axis when available.

Format is `tsv`.

Primary key is `votu`, `gene_id`.

`votu` references `votu` in `votu_catalog@1` member `representatives`.

Additional columns must be declared.

| Field | Type | Unit | Required | Nullable | Constraints | Meaning |
| --- | --- | --- | --- | --- | --- | --- |
| `votu` | `string` | identifier | yes | no |  | Stable identifier of the representative in the selected vOTU catalog. |
| `gene_id` | `string` | identifier | yes | no |  | Gene identifier unique within the representative. |
| `start` | `integer` | bp | yes | yes | minimum 1 | First annotated base on the representative when available. |
| `end` | `integer` | bp | yes | yes | minimum 1 | Last annotated base on the representative when available. |
| `strand` | `string` | orientation | yes | yes | one of `+`, `-` | Gene orientation on the representative when known. |
| `ko_ids` | `string_list` | KO | yes | yes | separator `;` | Reported KEGG orthology identifiers. Null indicates no KO value for this row. |
| `source` | `string` | label | yes | no |  | Originating annotation tool or imported annotation source. |
| `flags` | `string_list` | label | yes | yes | separator `;` | Source-defined annotation flags when supplied. |

### `host_links@1`

Reported vOTU to putative host links. A row reports the source's inference at its recorded resolution. The link does not establish infection or causality.

Format is `tsv`.

Primary key is `votu`, `host_id`, `host_rank`, `source`, `method`.

`votu` references `votu` in `votu_catalog@1` member `representatives`.

Additional columns must be declared.

| Field | Type | Unit | Required | Nullable | Constraints | Meaning |
| --- | --- | --- | --- | --- | --- | --- |
| `votu` | `string` | identifier | yes | no |  | Stable identifier of the representative in the selected vOTU catalog. |
| `host_id` | `string` | identifier | yes | no |  | Reported host taxon or genome identifier. |
| `host_rank` | `string` | label | yes | no |  | Resolution of the link, such as genus or genome. |
| `source` | `string` | label | yes | no |  | Originating host-link evidence source. |
| `method` | `string` | label | yes | no |  | Evidence method as reported by the source. |
| `score` | `number` | source_score | yes | yes |  | Finite source score when available. Scores from different methods may have different scales. |

### `mag_features@1`

One row per MAG in an annotation or feature product, with a public assessment state. Producers declare the additional typed annotation columns.

Format is `tsv`.

Primary key is `mag_id`.

`mag_id` references `mag_id` in `mag_set@1`.

Additional columns are allowed.

Every additional column must have a producer field declaration.

| Field | Type | Unit | Required | Nullable | Constraints | Meaning |
| --- | --- | --- | --- | --- | --- | --- |
| `mag_id` | `string` | identifier | yes | no |  | Representative identifier in the selected MAG set. |
| `state` | `string` | state | yes | no | one of `completed`, `disabled`, `unavailable`, `empty_candidates`, `filtered_all`, `no_hits`, `not_applicable`, `failed` | Assessment status of this MAG in the feature product. |

### `mag_set@1`

Identity of the MAG representatives selected for a product. Sample origin and genome-file digest can be missing when an archival import lacks the corresponding provenance.

Format is `tsv`.

Primary key is `mag_id`.

Additional columns must be declared.

| Field | Type | Unit | Required | Nullable | Constraints | Meaning |
| --- | --- | --- | --- | --- | --- | --- |
| `mag_id` | `string` | identifier | yes | no |  | Unique identifier of a MAG representative. |
| `sample_id` | `string` | identifier | yes | yes |  | Source sample of the representative when recorded. |
| `genome_sha256` | `string` | sha256 | yes | yes | matches `^[0-9a-f]{64}$` | SHA-256 of the representative genome file bytes when available. |

### `proteins@1`

Exact saved protein FASTA and its SHA-256.

Format is `bundle`.

The manifest contains `metadata` and `files`. Each file path is relative to the manifest.

| Field | Type | Unit | Required | Nullable | Constraints | Meaning |
| --- | --- | --- | --- | --- | --- | --- |
| `fasta_sha256` | `string` | sha256 | yes | no | matches `^[0-9a-f]{64}$` | SHA-256 of the selected FASTA bytes. |

#### `fasta`

Selected unmodified FASTA.

Format is `bytes`.

File bytes match the bundle digest `fasta_sha256`.

### `sample_features@1`

One row per sample within a feature product. Producers declare the additional typed processing metrics, such as read QC, assembly summaries, or candidate support.

Format is `tsv`.

Primary key is `sample_id`.

Additional columns are allowed.

Every additional column must have a producer field declaration.

| Field | Type | Unit | Required | Nullable | Constraints | Meaning |
| --- | --- | --- | --- | --- | --- | --- |
| `sample_id` | `string` | identifier | yes | no |  | Identifier on the run's sample axis. |

### `sequence_identity@1`

Identity and provenance of an observed sequence. Whole-sequence rows leave parent and region bounds missing. Subregions use one-based inclusive coordinates on the named parent.

Format is `tsv`.

Primary key is `sequence_id`.

`parent_id` references `sequence_id` in `sequence_identity@1`.

Additional columns must be declared.

`parent_id`, `region_start`, `region_end` are present together or all missing.

`region_start` is at or before `region_end`.

| Field | Type | Unit | Required | Nullable | Constraints | Meaning |
| --- | --- | --- | --- | --- | --- | --- |
| `sequence_id` | `string` | identifier | yes | no |  | Unique identifier of the observed sequence. |
| `parent_id` | `string` | identifier | yes | yes |  | Identifier of the parent sequence when this row is a subregion. |
| `region_start` | `integer` | bp | yes | yes | minimum 1 | First position on the parent. Coordinates are one-based and inclusive. |
| `region_end` | `integer` | bp | yes | yes | minimum 1 | Last position on the parent. Must be at or after region_start. |
| `sequence_sha256` | `string` | sha256 | yes | no | matches `^[0-9a-f]{64}$` | SHA-256 of the uppercased sequence symbols without the FASTA header or wrapping. |

### `status@1`

Public result state with explicit source origin. Legacy state words are accepted through the legacy adapter before entering this contract.

Format is `json`.

Additional fields are allowed.

| Field | Type | Unit | Required | Nullable | Constraints | Meaning |
| --- | --- | --- | --- | --- | --- | --- |
| `output_schema_version` | `integer` | version | yes | no | one of `1` | Version of the public status record format. |
| `state` | `string` | state | yes | no | one of `completed`, `disabled`, `unavailable`, `empty_candidates`, `filtered_all`, `no_hits`, `not_applicable`, `failed` | Public result state. |
| `origin` | `string` | label | yes | no | one of `this_run`, `imported` | Whether this run made the product or it was imported. |

### `votu_catalog@1`

Representative and membership of the selected vOTU catalog. A bundle names the representative, member, and cluster tables. Sample provenance belongs to each member.

Format is `bundle`.

The manifest contains `metadata` and `files`. Each file path is relative to the manifest.

| Field | Type | Unit | Required | Nullable | Constraints | Meaning |
| --- | --- | --- | --- | --- | --- | --- |
| `catalog_sha256` | `string` | sha256 | yes | no | matches `^[0-9a-f]{64}$` | SHA-256 of the exact representative sequence file bytes. |

#### `clusters`

Format is `tsv`.

Primary key is `votu`.

`votu` references `votu` in `votu_catalog@1` member `representatives`.

Additional columns must be declared.

| Field | Type | Unit | Required | Nullable | Constraints | Meaning |
| --- | --- | --- | --- | --- | --- | --- |
| `votu` | `string` | identifier | yes | no |  | Stable identifier of the representative in the selected vOTU catalog. |
| `member_count` | `integer` | sequence | yes | no | minimum 1 | Number of member sequences including the representative. |

#### `members`

Format is `tsv`.

Primary key is `sequence_id`.

`votu` references `votu` in `votu_catalog@1` member `representatives`.

`sequence_id` references `sequence_id` in `sequence_identity@1`.

Additional columns must be declared.

| Field | Type | Unit | Required | Nullable | Constraints | Meaning |
| --- | --- | --- | --- | --- | --- | --- |
| `votu` | `string` | identifier | yes | no |  | Stable identifier of the representative in the selected vOTU catalog. |
| `sequence_id` | `string` | identifier | yes | no |  | Catalog member sequence assigned to this vOTU. |
| `sample_id` | `string` | identifier | yes | yes |  | Source sample of the member when recorded. |

#### `representatives`

Format is `tsv`.

Primary key is `votu`.

`sequence_id` references `sequence_id` in `sequence_identity@1`.

Additional columns must be declared.

| Field | Type | Unit | Required | Nullable | Constraints | Meaning |
| --- | --- | --- | --- | --- | --- | --- |
| `votu` | `string` | identifier | yes | no |  | Stable identifier of the representative in the selected vOTU catalog. |
| `sequence_id` | `string` | identifier | yes | no |  | Sequence selected as the cluster representative. |

#### `sequence_file`

Exact representative sequence-file bytes tied to the catalog digest.

Format is `bytes`.

File bytes match the bundle digest `catalog_sha256`.

### `votu_features@1`

Features keyed to the selected vOTU catalog. A producer can declare multiple typed value columns, each with its unit, description, and optional compatibility table column name.

Format is `tsv`.

Primary key is `votu`.

`votu` references `votu` in `votu_catalog@1` member `representatives`.

Additional columns are allowed.

Every additional column must have a producer field declaration.

| Field | Type | Unit | Required | Nullable | Constraints | Meaning |
| --- | --- | --- | --- | --- | --- | --- |
| `votu` | `string` | identifier | yes | no |  | Stable identifier of the representative in the selected vOTU catalog. |

## Module product declarations

### `assembly.sample_features`

Product type is `sample_features@1`.

- `status` is `products/sample_features.status.json`.
- `table` is `products/sample_features.tsv`.

### `catalog_quality.quality`

Product type is `votu_features@1`.

- `status` is `products/quality.status.json`.
- `table` is `products/quality.tsv`.

| Field | Type | Unit | Compatibility name | Meaning |
| --- | --- | --- | --- | --- |
| `checkv_quality` | `string` | label | `checkv_quality` | Reported quality class |
| `completeness` | `number` | percent | `checkv_completeness` | Reported completeness estimate |
| `contamination` | `number` | percent | `checkv_contamination` | Reported contamination estimate |
| `contig_length` | `integer` | bp | `checkv_contig_length` | Reported representative length |
| `provirus` | `string` | label | `checkv_provirus` | Recorded provirus flag |
| `proviral_length` | `integer` | bp | `checkv_proviral_length` | Reported proviral length |
| `gene_count` | `integer` | genes | `checkv_gene_count` | Reported gene count |
| `viral_genes` | `integer` | genes | `checkv_viral_genes` | Reported viral gene count |
| `host_genes` | `integer` | genes | `checkv_host_genes` | Reported host gene count |
| `miuvig_quality` | `string` | label | `checkv_miuvig_quality` | Reported MIUViG quality class |
| `completeness_method` | `string` | label | `checkv_completeness_method` | Recorded completeness method and confidence |
| `kmer_freq` | `number` | frequency | `checkv_kmer_freq` | Reported k-mer frequency |
| `warnings` | `string` | text | `checkv_warnings` | Reported quality warnings |

### `contamination_flags.flags`

Product type is `votu_features@1`.

- `status` is `products/flags.status.json`.
- `table` is `products/flags.tsv`.

| Field | Type | Unit | Compatibility name | Meaning |
| --- | --- | --- | --- | --- |
| `likely_bacterial` | `string` | label | `likely_bacterial` | Recorded likely-bacterial flag |
| `plasmid_like` | `string` | label | `plasmid_like` | Recorded plasmid-like flag |
| `flags` | `string` | label | `contamination_flags` | Recorded contamination flag list |
| `reason` | `string` | text | `contamination_flag_reason` | Recorded flag evidence or unresolved reason |
| `genomad_virus_score` | `number` | source_score |  | Recorded score from the saved flag table |
| `genomad_chromosome_score` | `number` | source_score |  | Recorded score from the saved flag table |
| `ribosomal_protein_genes` | `integer` | count |  | Recorded count from the saved flag table |

### `crispr_host_prediction.features`

Product type is `votu_features@1`.

- `status` is `products/features.status.json`.
- `table` is `products/features.tsv`.

| Field | Type | Unit | Compatibility name | Meaning |
| --- | --- | --- | --- | --- |
| `host` | `string` | identifier | `crispropendb_host` | Reported host label |
| `native_level` | `string` | source_level | `crispropendb_native_level` | Native method level |
| `host_rank` | `string` | label | `crispropendb_host_rank` | Native reported rank including unresolved combinations |
| `status` | `string` | label | `crispropendb_status` | Per-vOTU native prediction status |

### `crispr_host_prediction.links`

Product type is `host_links@1`.

- `table` is `products/host_links.tsv`.

### `crispr_host_prediction.links_status`

Product type is `status@1`.

- `status` is `products/host_links.status.json`.

### `host_prediction.features`

Product type is `votu_features@1`.

- `status` is `products/features.status.json`.
- `table` is `products/features.tsv`.

| Field | Type | Unit | Compatibility name | Meaning |
| --- | --- | --- | --- | --- |
| `host_lineage` | `string` | lineage | `iphop_host_lineage` | Reported lineage in the existing summary |
| `confidence_score` | `string` | source_score | `iphop_confidence_score` | Reported confidence text |
| `methods` | `string` | label | `iphop_methods` | Reported evidence methods |
| `aai_closest_ref` | `string` | source_score | `iphop_aai_closest_ref` | Reported nearest-reference AAI text |
| `candidate_count` | `integer` | records | `iphop_candidate_count` | Count in the existing summary |
| `candidates` | `string` | text | `iphop_candidates` | Reported candidates and scores |
| `shared_lineage` | `string` | lineage | `iphop_shared_lineage` | Shared lineage in the existing summary |
| `host_domain` | `string` | label | `iphop_host_domain` | Recorded host lineage domain |
| `host_phylum` | `string` | label | `iphop_host_phylum` | Recorded host lineage phylum |
| `host_class` | `string` | label | `iphop_host_class` | Recorded host lineage class |
| `host_order` | `string` | label | `iphop_host_order` | Recorded host lineage order |
| `host_family` | `string` | label | `iphop_host_family` | Recorded host lineage family |
| `host_genus` | `string` | label | `iphop_host_genus` | Recorded host lineage genus |

### `host_prediction.links`

Product type is `host_links@1`.

- `status` is `products/host_links.status.json`.
- `table` is `products/host_links.tsv`.

### `host_prediction.links_status`

Product type is `status@1`.

- `status` is `products/host_links.status.json`.

### `lifestyle_summary.summary_status`

Product type is `status@1`.

- `record` is `status.json`.

### `mag_abundance.sample_tables`

Product type is `status@1`.

- `record` is `mag_abundance.status.json`.

### `mag_annotation.functions`

Product type is `mag_features@1`.

- `status` is `mag_features.status.json`.
- `table` is `mag_features.tsv`.

### `mag_catalog.representatives`

Product type is `mag_set@1`.

- `status` is `mag_set.status.json`.
- `table` is `mag_set.tsv`.

### `microbial_profiles.kraken_taxonomy`

Product type is `status@1`.

- `microbial_taxonomy` is `kraken2/kraken2_taxonomy_table.tsv.table.json`.

### `phabox.phabox`

Product type is `votu_features@1`.

- `status` is `status.json`.
- `table` is `features.tsv`.

| Field | Type | Unit | Compatibility name | Meaning |
| --- | --- | --- | --- | --- |
| `lineage` | `string` | lineage | `phabox_lineage` |  |
| `realm` | `string` | lineage | `phabox_realm` |  |
| `kingdom` | `string` | lineage | `phabox_kingdom` |  |
| `phylum` | `string` | lineage | `phabox_phylum` |  |
| `class` | `string` | lineage | `phabox_class` |  |
| `order` | `string` | lineage | `phabox_order` |  |
| `family` | `string` | lineage | `phabox_family` |  |
| `genus` | `string` | lineage | `phabox_genus` |  |
| `genus_cluster` | `string` | label | `phabox_genus_cluster` |  |
| `lifestyle` | `string` | label | `phabox_lifestyle` |  |
| `host` | `string` | label | `phabox_host` |  |
| `host_method` | `string` | label | `phabox_host_method` |  |
| `lifestyle_score` | `string` | source_value | `phabox_lifestyle_score` |  |
| `host_score` | `string` | source_value | `phabox_host_score` |  |
| `host_ncbi_lineage` | `string` | lineage | `phabox_host_ncbi_lineage` |  |
| `host_gtdb_lineage` | `string` | lineage | `phabox_host_gtdb_lineage` |  |

### `protein_prediction.proteins`

Product type is `proteins@1`.

- `fasta` is `products/proteins.faa`.
- `manifest` is `products/proteins.json`.

### `qc.sample_features`

Product type is `sample_features@1`.

- `status` is `products/sample_features.status.json`.
- `table` is `products/sample_features.tsv`.

### `taxonomy_consensus.taxonomy`

Product type is `votu_features@1`.

- `status` is `status.json`.
- `table` is `taxonomy.tsv`.

| Field | Type | Unit | Compatibility name | Meaning |
| --- | --- | --- | --- | --- |
| `source` | `string` | label | `consensus_source` |  |
| `confidence` | `string` | label | `consensus_confidence` |  |
| `realm` | `string` | lineage | `consensus_realm` |  |
| `kingdom` | `string` | lineage | `consensus_kingdom` |  |
| `phylum` | `string` | lineage | `consensus_phylum` |  |
| `class` | `string` | lineage | `consensus_class` |  |
| `order` | `string` | lineage | `consensus_order` |  |
| `family` | `string` | lineage | `consensus_family` |  |
| `genus` | `string` | lineage | `consensus_genus` |  |
| `rank` | `string` | rank | `consensus_rank` |  |
| `finer_rank_sources` | `string` | source_values | `consensus_finer_rank_sources` |  |
| `family_source` | `string` | label | `consensus_family_source` |  |
| `phabox_family_check` | `string` | label | `phabox_family_check` |  |

### `viral_abundance.breadth_filtered`

Product type is `abundance_set@1`.

- `counts` is `breadth_filtered/votu_counts_breadth_filtered.tsv`.
- `manifest` is `breadth_filtered/abundance-set.product.json`.
- `mean_depth` is `breadth_filtered/votu_mean_depth.tsv`.
- `rpkm` is `breadth_filtered/votu_rpkm.tsv`.
- `tpm` is `breadth_filtered/votu_tpm.tsv`.

### `viral_abundance.breadth_filtered_status`

Product type is `status@1`.

- `record` is `breadth_filtered/abundance-status.product.json`.

### `viral_abundance.default`

Product type is `abundance_set@1`.

- `counts` is `votu_counts_breadth_filtered.tsv`.
- `manifest` is `abundance-set.product.json`.
- `mean_depth` is `votu_mean_depth.tsv`.
- `rpkm` is `votu_rpkm.tsv`.
- `tpm` is `votu_tpm.tsv`.

### `viral_abundance.default_status`

Product type is `status@1`.

- `record` is `abundance-status.product.json`.

### `viral_abundance.primary`

Product type is `abundance_set@1`.

- `counts` is `coverm_primary/votu_counts_breadth_filtered.tsv`.
- `manifest` is `coverm_primary/abundance-set.product.json`.
- `mean_depth` is `coverm_primary/votu_mean_depth.tsv`.
- `rpkm` is `coverm_primary/votu_rpkm.tsv`.
- `tpm` is `coverm_primary/votu_tpm.tsv`.

### `viral_abundance.primary_status`

Product type is `status@1`.

- `record` is `coverm_primary/abundance-status.product.json`.

### `viral_abundance.strict`

Product type is `abundance_set@1`.

- `counts` is `coverm_strict/votu_counts_breadth_filtered.tsv`.
- `manifest` is `coverm_strict/abundance-set.product.json`.
- `mean_depth` is `coverm_strict/votu_mean_depth.tsv`.
- `rpkm` is `coverm_strict/votu_rpkm.tsv`.
- `tpm` is `coverm_strict/votu_tpm.tsv`.

### `viral_abundance.strict_status`

Product type is `status@1`.

- `record` is `coverm_strict/abundance-status.product.json`.

### `viral_annotation.dramv`

Product type is `votu_features@1`.

- `status` is `dramv/features.status.json`.
- `table` is `dramv/features.tsv`.

| Field | Type | Unit | Compatibility name | Meaning |
| --- | --- | --- | --- | --- |
| `gene_count` | `integer` | count | `dramv_gene_count` |  |
| `ko_count` | `integer` | count | `dramv_ko_count` |  |
| `pfam_count` | `integer` | count | `dramv_pfam_count` |  |
| `cazy_count` | `integer` | count | `dramv_cazy_count` |  |
| `flagged_gene_count` | `integer` | count | `dramv_flagged_gene_count` |  |
| `metabolic_gene_count` | `integer` | count | `dramv_metabolic_gene_count` |  |
| `amg_gene_count` | `integer` | count | `dramv_amg_gene_count` |  |
| `transposon_count` | `integer` | count | `dramv_transposon_count` |  |
| `ko_ids` | `string` | source_values | `dramv_ko_ids` |  |
| `kegg_hits` | `string` | source_values | `dramv_kegg_hits` |  |
| `pfam_hits` | `string` | source_values | `dramv_pfam_hits` |  |
| `cazy_ids` | `string` | source_values | `dramv_cazy_ids` |  |
| `amg_flags` | `string` | source_values | `dramv_amg_flags` |  |
| `rank_summary` | `string` | source_values | `dramv_rank_summary` |  |

### `viral_annotation.dramv_genes`

Product type is `gene_annotations@1`.

- `status` is `dramv/genes.status.json`.
- `table` is `dramv/genes.tsv`.

### `viral_annotation.eggnog`

Product type is `votu_features@1`.

- `status` is `eggnog/features.status.json`.
- `table` is `eggnog/features.tsv`.

| Field | Type | Unit | Compatibility name | Meaning |
| --- | --- | --- | --- | --- |
| `gene_count` | `integer` | count | `eggnog_gene_count` |  |
| `cog_category_count` | `integer` | count | `eggnog_cog_category_count` |  |
| `ko_count` | `integer` | count | `eggnog_ko_count` |  |
| `ec_count` | `integer` | count | `eggnog_ec_count` |  |
| `pfam_count` | `integer` | count | `eggnog_pfam_count` |  |
| `cazy_count` | `integer` | count | `eggnog_cazy_count` |  |
| `cog_categories` | `string` | source_values | `eggnog_cog_categories` |  |
| `preferred_names` | `string` | source_values | `eggnog_preferred_names` |  |
| `go_terms` | `string` | source_values | `eggnog_go_terms` |  |
| `ec` | `string` | source_values | `eggnog_ec` |  |
| `ko` | `string` | source_values | `eggnog_ko` |  |
| `pathways` | `string` | source_values | `eggnog_pathways` |  |
| `modules` | `string` | source_values | `eggnog_modules` |  |
| `reactions` | `string` | source_values | `eggnog_reactions` |  |
| `cazy` | `string` | source_values | `eggnog_cazy` |  |
| `pfam` | `string` | source_values | `eggnog_pfam` |  |

### `viral_annotation.genomad`

Product type is `votu_features@1`.

- `status` is `genomad/features.status.json`.
- `table` is `genomad/features.tsv`.

| Field | Type | Unit | Compatibility name | Meaning |
| --- | --- | --- | --- | --- |
| `lineage` | `string` | lineage | `genomad_lineage` |  |
| `realm` | `string` | lineage | `genomad_realm` |  |
| `kingdom` | `string` | lineage | `genomad_kingdom` |  |
| `phylum` | `string` | lineage | `genomad_phylum` |  |
| `class` | `string` | lineage | `genomad_class` |  |
| `order` | `string` | lineage | `genomad_order` |  |
| `family` | `string` | lineage | `genomad_family` |  |
| `genus` | `string` | lineage | `genomad_genus` |  |
| `agreement` | `string` | source_value | `genomad_agreement` |  |
| `taxid` | `string` | identifier | `genomad_taxid` |  |

### `viral_annotation.imgvr`

Product type is `votu_features@1`.

- `status` is `imgvr/features.status.json`.
- `table` is `imgvr/features.tsv`.

| Field | Type | Unit | Compatibility name | Meaning |
| --- | --- | --- | --- | --- |
| `uvig` | `string` | identifier | `imgvr_uvig` |  |
| `subject` | `string` | identifier | `imgvr_subject` |  |
| `qualifying_uvig` | `string` | identifier | `imgvr_qualifying_uvig` |  |
| `pident` | `number` | percent | `imgvr_pident` |  |
| `qcov` | `number` | fraction | `imgvr_qcov` |  |
| `scov` | `number` | fraction | `imgvr_scov` |  |
| `qcov_hsp_union` | `number` | fraction | `imgvr_qcov_hsp_union` |  |
| `scov_hsp_union` | `number` | fraction | `imgvr_scov_hsp_union` |  |
| `bitscore` | `number` | score | `imgvr_bitscore` |  |
| `evalue` | `string` | source_value | `imgvr_evalue` |  |
| `best_target_qualifies` | `boolean` | boolean | `imgvr_best_target_qualifies` |  |
| `any_target_qualifies` | `boolean` | boolean | `imgvr_any_target_qualifies` |  |
| `qualifying_target_count` | `integer` | count | `imgvr_qualifying_target_count` |  |
| `identity_method` | `string` | label | `imgvr_identity_method` |  |

### `viral_annotation.phabox`

Product type is `votu_features@1`.

- `status` is `phabox/features.status.json`.
- `table` is `phabox/features.tsv`.

| Field | Type | Unit | Compatibility name | Meaning |
| --- | --- | --- | --- | --- |
| `lineage` | `string` | lineage | `phabox_lineage` |  |
| `realm` | `string` | lineage | `phabox_realm` |  |
| `kingdom` | `string` | lineage | `phabox_kingdom` |  |
| `phylum` | `string` | lineage | `phabox_phylum` |  |
| `class` | `string` | lineage | `phabox_class` |  |
| `order` | `string` | lineage | `phabox_order` |  |
| `family` | `string` | lineage | `phabox_family` |  |
| `genus` | `string` | lineage | `phabox_genus` |  |
| `genus_cluster` | `string` | label | `phabox_genus_cluster` |  |
| `lifestyle` | `string` | label | `phabox_lifestyle` |  |
| `host` | `string` | label | `phabox_host` |  |
| `host_method` | `string` | label | `phabox_host_method` |  |
| `lifestyle_score` | `string` | source_value | `phabox_lifestyle_score` |  |
| `host_score` | `string` | source_value | `phabox_host_score` |  |
| `host_ncbi_lineage` | `string` | lineage | `phabox_host_ncbi_lineage` |  |
| `host_gtdb_lineage` | `string` | lineage | `phabox_host_gtdb_lineage` |  |

### `viral_catalog.catalog`

Product type is `votu_catalog@1`.

- `clusters` is `products/clusters.tsv`.
- `manifest` is `catalog.product.json`.
- `members` is `products/members.tsv`.
- `representatives` is `products/representatives.tsv`.
- `sequence_file` is `representatives.fna`.

### `viral_catalog.catalog_status`

Product type is `status@1`.

- `record` is `products/catalog_status.json`.

### `viral_catalog.member_identities`

Product type is `sequence_identity@1`.

- `table` is `products/sequence_identity.tsv`.

### `viral_catalog.membership`

Product type is `votu_features@1`.

- `status` is `products/membership_features.status.json`.
- `table` is `products/membership_features.tsv`.

| Field | Type | Unit | Compatibility name | Meaning |
| --- | --- | --- | --- | --- |
| `length` | `integer` | bp |  | Representative sequence length |
| `cluster_member_count` | `integer` | sequence | `cluster_member_count` | Recorded member count |
| `cluster_source_sample_count` | `integer` | sample | `cluster_source_sample_count` | Distinct recorded sample origins |
| `cluster_source_samples` | `string` | identifier list | `cluster_source_samples` | Recorded sample origins in lexical order |

### `viral_detection.candidate_identities`

Product type is `sequence_identity@1`.

- `table` is `products/sequence_identity.tsv`.

### `viral_detection.identity_status`

Product type is `status@1`.

- `record` is `products/identity_status.json`.

### `viral_detection.sample_features`

Product type is `sample_features@1`.

- `status` is `products/sample_features.status.json`.
- `table` is `products/sample_features.tsv`.

### `viral_quality.sample_features`

Product type is `sample_features@1`.

- `status` is `products/sample_features.status.json`.
- `table` is `products/sample_features.tsv`.

<!-- END GENERATED PRODUCT CONTRACTS -->

## Compatibility appendix for existing result tables

Use these tables for downstream analysis; everything else under `RUN/results/` is evidence,
audit or intermediate output ([where files are](outputs.md)). All paths are relative to the run
directory. Columns are listed as the producing script writes them; `tests/test_data_dictionary.py`
fails if a listed column disappears from that script.

### How the tables join

One identifier names a vOTU everywhere: `representative_id` (catalog) = row label `vOTU`
(abundance matrices) = `votu` (summary tables, flags) = `scaffold` (AMG genes). Samples are the
`sample` IDs of `samples.tsv`: column headers of the matrices, `sample_id` or `sample` elsewhere.

### Undefined statistics (decision B5-D6)

A statistic that is not defined is `NA` (`null` in JSON), never 0 or 1, and a reason column or key
says why: a ratio whose denominator is zero, a correlation over too few values or over ranks without
variance (all values tied), a comparison of two runs that share no sample. The Jaccard index of two
empty sets is `NA` (`both_sets_empty`); of an empty and a non-empty set it is 0. This holds for
`mapping_policy_sensitivity.tsv` (its `*_reason` columns, [below](#abundance-resultsviral_abundance))
and for `pipeline.py compare` (`compare.json` `not_computed` and `diversity[].mean_shannon_reason`;
[outputs](outputs.md)). Tables with their own `NA` rule say so where they are described (for example
Shannon of a sample with zero total abundance).

### Viral candidates (`results/viral_detection/<sample>/`, `results/viral_quality/<sample>/`)

Coordinates are 1-based and inclusive, as in CheckV's `START-END/LENGTH`; a whole sequence is 1 to its
length.

`viral_detection/<sample>/sources.tsv`: one row per distinct candidate sequence (key `candidate_id`, the
FASTA ID in `candidates.fna`).
<!-- columns: modules/viral_detection/scripts/merge_candidates.py -->

| Column | Meaning |
|---|---|
| `candidate_id` | `viral_candidate_N_` plus the first 16 hex digits of the sequence's SHA-256 |
| `source_tools` | tools that called this exact sequence (comma-separated); the selection's `multi_tool` reads it |
| `source_ids` | each call as `TOOL:ID` (`;`-separated), with `source_descriptions` the rest of its header |
| `parent_id` | assembly contig the sequence lies on, with `region_start` and `region_end`; `NA` when no call could be placed (status `call_locations`); `;`-separated if identical calls lie on different contigs |
| `exact_tool_count` | number of tools in `source_tools` |
| `overlap_tool_count` | tools with a call overlapping this sequence by at least 1 bp on the same contig, its own tools included (a whole-contig call and a trimmed region of that contig share support); listed in `overlap_tools`; reported only, the selection does not read it; `NA` when not placed |

`viral_quality/<sample>/decisions.tsv`: one row per sequence CheckV returned (key `contig_id`, the ID in
`community.fna`, `genome_quality.fna` or `uncertain.fna`).
<!-- columns: modules/viral_quality/scripts/quality.py -->

| Column | Meaning |
|---|---|
| `contig_id` | the candidate, or a CheckV viral region `PARENT_N` of it |
| `parent_contig_id` | the candidate CheckV read, with `region_start`, `region_end` and `coordinates` (`START-END/LENGTH`, empty for a whole sequence) |
| `quality_evidence_scope` | whose CheckV row the decision read: `contig` (a sequence without host region, its own first-pass row) or `region_checkv_rerun` (a viral region CheckV cut from the candidate, one or several, read on its own row from a second CheckV pass, `region_quality_summary.tsv`). Runs before 2026-11-19 (decision B4-D2) also have `parent_single_region`: the only region of a parent read on the parent's row, whose contamination is the parent's host share |
| `checkv_file` | the CheckV `quality_summary.tsv` that row comes from |
| `contamination` | CheckV contamination, % (`NA` when CheckV gave none) |
| `contamination_known` | `false` when `contamination` is `NA`; the thresholds then read 0, so such a row passes the contamination limits (counted in `status.json` `contamination_unknown`) |
| `multi_tool` | `true` when `source_tools` holds more than one tool; with `min_viral_genes: 0` (default) it does not change any decision |
| `exact_tool_count` | tools in `source_tools`; `overlap_tool_count` copies `viral_detection`'s column (`NA` without it) |
| `community_decision` | `keep` or `exclude` for `community.fna`, with `genome_quality_decision` and `reason` |
| `proviral_in_rerun` | `true` when the second CheckV pass still calls the region a provirus (it found a host flank); the region is kept as the first pass cut it and is not cut again, and that pass's contamination is its row's. `false` for other regions, `NA` for a sequence without host region (counted in `status.json` `regions_proviral_in_rerun`) |

### vOTU catalog (`results/viral_catalog/`)

`representatives.fna` holds one sequence per vOTU; its FASTA ID is the vOTU identifier.
`status.json` records how pairs were compared: `ani_method` (`unique_columns`, the default, counts every
query and target base of the BLAST alignments at most once; `checkv_anicalc` is CheckV's HSP-length-weighted
identity, kept to reproduce earlier catalogs), `blast_fields` (the BLAST columns, read by name) and, with
`unique_columns`, `pair_ani`: counts of pairs, pairs meeting the thresholds, `pairs_passing_only_in_reverse`
(pairs whose only passing row is the reverse one; see `passes_only_in_reverse` below), pairs with trimmed columns,
`order_sensitive_pairs` (pairs another valid HSP order would move across the thresholds), `order_search`
(pairs per kind of order search; `fixed_alternatives` pairs had more than five overlapping HSPs and only three
orders checked, so the flag can miss one), pairs whose outcome differs from anicalc's, `audit` (the path of
`pair_ani_audit.tsv`) and `order_sensitive_clustering`: aniclust run once more on the ANI table with every
order-sensitive pair given its other outcome (the minimum or maximum of each value over the orders checked), all
at once. Its `changes_clustering` is `true` when the vOTUs then differ, which happens exactly when reversing one
such pair alone already changes them; `votus`, `votus_with_outcomes_reversed`, `clusters_differing` (vOTUs not
reproduced), `sequences_moved` (sequences with another representative) and `reversed_clusters` (that clustering,
in the work directory) describe the difference; `rerun` is `false` when there is no order-sensitive pair. Catalogs
built before 2026-11-19 (decision B4-D3) have the audit table in `work/viral_catalog/clustering/` and no
`order_sensitive_clustering`.

`pair_ani_audit.tsv` (with `unique_columns`; header-only for an empty catalog): one row per sequence pair with
an HSP of E-value at most 1e-3 (key `qname`, `tname`). Both directions are listed; a sequence joins a vOTU only
through the row whose `qname` is the longer sequence (on equal length, the one earlier in the catalog FASTA), the
pair's forward row; the other direction is its reverse row.
<!-- columns: workflow/scripts/catalogs/pair_ani.py -->

| Column | Meaning |
|---|---|
| `qname` | query sequence (`joint_id`), with `tname` the target; `qlen`, `tlen` their lengths |
| `hsps` | HSPs after the E-value filter; `hsps_used` those with an accepted column (`num_alns` of the ANI table) |
| `aligned_columns` | alignment columns of those HSPs; `accepted_columns` the columns counted (each query and target base at most once), of which `identical_columns` and `accepted_gap_columns`; `trimmed_columns` = aligned - accepted |
| `accepted_gap_columns` | gap columns counted; a gap column holds a base of one sequence only and is judged by that base alone, also inside an HSP whose other columns were trimmed (decision B4-D4) |
| `query_positions` | distinct query bases in accepted columns (behind `qcov`); `target_positions` the same for the target |
| `pid` | identical / accepted columns, %; `qcov`, `tcov` = query or target positions / length, %; rounded to two decimals, as aniclust compares them |
| `meets_thresholds` | `true` when the row passes `ani_percent` and `shorter_sequence_coverage_percent` in the default HSP order as aniclust tests its ANI row: the coverage threshold is applied to `tcov`, the target's coverage. This decides the pair only in its forward row (`qname` the longer sequence); a reverse row is never used for clustering, so there `shorter_sequence_coverage` and `passes_only_in_reverse` say whether the pair meets the thresholds |
| `order_search` | how other HSP orders were checked: `no_trimmed_columns`, `cannot_meet_coverage`, `all_permutations` (every order of up to five overlapping HSPs) or `fixed_alternatives` (three orders); `orders_checked` how many |
| `pid_min` | lowest `pid` over the orders checked, with `pid_max`, `qcov_min`, `qcov_max`, `tcov_min`, `tcov_max` |
| `order_sensitive` | `true` when another order checked moves the pair across a threshold |
| `checkv_anicalc_pid` | the pair by the vendored anicalc formulas, with `checkv_anicalc_qcov`, `checkv_anicalc_tcov` and `checkv_anicalc_meets_thresholds`; for comparison only |
| `shorter_sequence_coverage` | coverage of the pair's shorter sequence in this row, %: `tcov` in a forward row, `qcov` in a reverse row (`qname` the shorter sequence; on equal length the one later in the catalog FASTA). Since 2026-11-20 (audit V33 part (a)) |
| `passes_only_in_reverse` | `true` on a reverse row that passes `ani_percent` with `shorter_sequence_coverage` at or above `shorter_sequence_coverage_percent`, when the pair's forward row does not pass or is absent: the pair meets the thresholds only in the direction aniclust does not use, so the two sequences are in different vOTUs. Reported only; whether such pairs should join is an open rule (V33 part (b)). Since 2026-11-20 |

`membership.tsv`: one row per catalog input sequence (key `member_id`).
<!-- columns: modules/viral_catalog/scripts/build_catalog.py -->

| Column | Meaning |
|---|---|
| `representative_id` | vOTU the sequence belongs to (its centroid) |
| `member_id` | catalog-wide sequence ID (`joint_id` in `members.tsv`) |

`members.tsv`: where each catalog input sequence came from (key `joint_id`). A sample's own candidates (its
`viral_candidates` column, or `viral_detection`) carry its name. `inputs.viral_candidates`, the FASTA for
samples without their own, names no sample: it is collected once, however many sample rows use it, and its
sequences have an empty `sample_id` (since 2026-11-20, audit V50; before, each such sample row added a copy
of every sequence under its own name).
<!-- columns: modules/viral_catalog/scripts/build_catalog.py -->

| Column | Meaning |
|---|---|
| `joint_id` | catalog-wide sequence ID: `SAMPLE__ORIGINAL__HASH` (`HASH` the first 16 characters of `sequence_sha256`), or `ORIGINAL__HASH` for a sequence of no sample |
| `sample_id` | sample whose candidates contained the sequence; empty for a sequence from `inputs.viral_candidates` |
| `original_id` | ID in that sample's candidate FASTA |
| `original_description` | rest of the original FASTA header |
| `length` | sequence length, bp |
| `sequence_sha256` | SHA-256 of the sequence |
| `source_fasta` | file the sequence was read from |

### Abundance (`results/viral_abundance/`)

Each sample's reads are mapped once with BWA-MEM; every policy reads that BAM. A read (each mate of
a pair) counts at most once, through its primary alignment: secondary and supplementary alignments
are not used. Matrices have one row per vOTU (first column `vOTU`) and one column per sample, with
the same file names in each policy's folder. A vOTU counts in a sample only where the policy's
breadth rule holds; otherwise every matrix of that policy holds 0 for the pair.

| Policy | Folder | Reads counted | Breadth rule |
|---|---|---|---|
| `primary` (`default_policy`) | `coverm_primary/` | CoverM 0.8.0 contig mode, identity >= 90 %, aligned >= 75 % of the read, MAPQ >= 0 | CoverM covered fraction >= 0.75 |
| `strict` (if listed) | `coverm_strict/` | identity >= 95 %, aligned >= 75 %, MAPQ >= 10 | covered fraction >= 0.9 |
| `breadth_filtered` (always) | `breadth_filtered/` | every primary alignment (samtools) | samtools coverage percent >= `min_reference_coverage_percent` (90) |

`result_summary`, `amg_evidence`, `functional_summary` and `viral_diversity` (policy `default`)
read the matrices of `viral_abundance.default_policy` from that policy's folder (the values above
are the module defaults). The policies divide by different totals, so compare TPM and RPKM within
one policy only.

The run's default policy, copied (decision B4-D5): `results/viral_abundance/` itself holds a copy of
the default policy's `votu_counts_breadth_filtered.tsv`, `votu_tpm.tsv`, `votu_rpkm.tsv`,
`votu_mean_depth.tsv`, breadth table (under that policy's name: `votu_reference_breadth_fraction.tsv`
for a CoverM policy, `votu_reference_breadth_percent.tsv` for `breadth_filtered`) and
`sample_mapping_summary.tsv`, byte for byte, written by the job `publish_viral_abundance_default`.
Each file means what it means in the policy's folder (tables below). `status.json` there names the
copy: `default_policy`, `source` (the folder, for example `coverm_primary/`), `copied_files` and the
source's state. In runs of releases before B4-D5 these unprefixed names held `breadth_filtered`
whatever the default policy, `breadth_filtered/` did not exist, and `status.json` was
`breadth_filtered`'s own record (no `default_policy` key); `audit`, `compare`, `methods` and
`scripts/acceptance.py` tell the two apart by that record and read each policy from where its run
wrote it. A run whose recorded configuration names no `default_policy` is read as `breadth_filtered`
(B4-D5), unless it records the protocol `bwa_coverm_primary_strict` of a release before abundance
policies (its unprefixed matrices are CoverM's); such a run is refused with the reason.

CoverM policies (`coverm_primary/`, `coverm_strict/`):

| File | Value per vOTU and sample |
|---|---|
| `votu_counts_breadth_filtered.tsv` | CoverM `Read Count`: reads passing the policy's read filters |
| `votu_tpm.tsv` | CoverM `TPM`: RPKM / sum of RPKM over all vOTUs of the sample x 10^6, computed before the breadth rule; pairs below it are then set to 0 without renormalising, so a sample's TPM sums to 10^6 or less |
| `votu_rpkm.tsv` | CoverM `RPKM`: count x 10^9 / (length in bp x the sample's reads that pass the read filters and map to any vOTU); the breadth rule does not change the denominator, and it is not the sequenced library |
| `votu_mean_depth.tsv` | CoverM `Mean`: mean depth of the filtered reads, leaving out 75 bp at each end of the representative (CoverM default) |
| `votu_reference_breadth_fraction.tsv` | CoverM `Covered Fraction` (0 to 1); set to 0 below the breadth rule as well, so breadth under the floor is not reported |

`sample_mapping_summary.tsv` of a CoverM policy: one row per sample (key `sample_id`).
<!-- columns: workflow/scripts/abundance/aggregate_coverm.py -->

| Column | Meaning |
|---|---|
| `sample_id` | sample |
| `read_filtered_detected_votu` | vOTUs with at least one read passing the read filters |
| `breadth_retained_votu` | vOTUs passing the breadth rule |
| `min_reference_breadth_fraction` | the breadth floor used |
| `policy` | `primary` or `strict` |

Policy `breadth_filtered` (`breadth_filtered/`; the unprefixed names in runs of releases before B4-D5):

| File | Value per vOTU and sample |
|---|---|
| `votu_counts_breadth_filtered.tsv` | mapped reads, one per read: the primary alignment only (samtools idxstats of the records `samtools view -F UNMAP,SECONDARY,QCFAIL,DUP,SUPPLEMENTARY` keeps; each mate counts) |
| `votu_tpm.tsv` | (count / length in kb) / sum of that ratio over the sample's retained vOTUs x 10^6; a sample's TPM sums to 10^6 (or 0 when nothing is retained) |
| `votu_rpkm.tsv` | count x 10^9 / (sample's retained mapped reads x length in bp); the denominator is reads retained on the catalog after the breadth filter, not the sequenced library |
| `votu_mean_depth.tsv` | mean depth over the representative (samtools coverage of the same primary records) |
| `votu_reference_breadth_percent.tsv` | percent of the representative covered by the same primary records, before the filter |
| `unfiltered/votu_raw_mapped_reads.tsv` | mapped reads before the filter (audit only) |

`sample_mapping_summary.tsv` of `breadth_filtered`: one row per sample (key `sample_id`).
<!-- columns: modules/viral_abundance/scripts/breadth_filtered.py -->

| Column | Meaning |
|---|---|
| `sample_id` | sample |
| `raw_mapped_reads_to_catalog` | reads mapped to any representative |
| `retained_mapped_reads` | reads on vOTUs that pass the breadth filter (the RPKM denominator) |
| `raw_detected_votu` | vOTUs with at least one mapped read |
| `retained_votu` | vOTUs passing the breadth filter |
| `min_reference_coverage_percent` | the breadth floor used |

`mapping_policy_sensitivity.tsv` (only when both CoverM policies are listed): one row per sample (key
`sample_id`) comparing the `primary` and `strict` TPM matrices; a vOTU is detected where its TPM is
above 0. A reason column is empty when its value is a number.
<!-- columns: modules/viral_abundance/scripts/compare_policies.py -->

| Column | Meaning |
|---|---|
| `sample_id` | sample |
| `primary_detected` | vOTUs detected under `primary` |
| `strict_detected` | vOTUs detected under `strict` |
| `strict_over_primary` | `strict_detected` / `primary_detected`; `NA` when `primary_detected` is 0 |
| `detected_jaccard` | vOTUs detected under both / vOTUs detected under either; `NA` when neither detects any |
| `spearman_tpm` | Spearman correlation (tied values share their mean rank) of the two policies' TPM over the vOTUs either detects; `NA` with fewer than two such vOTUs or when one policy's values are all tied |
| `strict_over_primary_reason` | `no_primary_detection` when the ratio is `NA` |
| `detected_jaccard_reason` | `both_sets_empty` when the index is `NA` |
| `spearman_tpm_reason` | `both_sets_empty`, `fewer_than_2_votus` or `no_rank_variance` when the correlation is `NA` |

### Cross-tool summary (`results/result_summary/`)

`annotation.tsv`: one row per vOTU (key `votu`). Columns come in groups; a tool that did not
run leaves its columns empty and says so in `TOOL_state`. `TOOL_state` (`genomad_state` ...
`crispropendb_state`, `contamination_flags_state`) is a public result state
([results](results.md)): the state of this run's producer for its table (`completed`, `no_hits`,
`empty_candidates`, `filtered_all`), `completed` for an imported table (read and checked here;
`sources.tsv` gives its `origin`), `disabled` for a source that was not selected. Before 2026-11-20
(decision B5-D4) the words were `succeeded`, `no_candidates`, `all_filtered`, `provided` (any
import) and `not_run`; the readers in this repository translate them (`lib/states.py`).
<!-- columns: modules/result_summary/legacy-columns.json,modules/viral_annotation/module.yaml,modules/host_prediction/module.yaml,modules/catalog_quality/module.yaml -->

| Column | Meaning |
|---|---|
| `votu` | vOTU identifier |
| `length` | representative length, bp |
| `cluster_member_count` | catalog sequences in the vOTU. Imported clusters and members (`result_summary.imports`) meet the catalog's own membership rules first: each member in one vOTU, once, with one manifest row (otherwise `CFG021`, since 2026-11-20, audit V54) |
| `cluster_source_sample_count` | samples contributing members (`cluster_source_samples`, `;`-separated); a member of no sample (empty `sample_id` in `members.tsv`) counts as a member, not as a sample |
| `genomad_lineage` | geNomad taxonomy (also split per rank as `genomad_RANK`) |
| `phabox_lifestyle` | PhaBOX lifestyle call, with `phabox_lifestyle_score` |
| `iphop_host_lineage` | iPHoP host with the highest confidence score, with `iphop_confidence_score` and `iphop_methods` |
| `iphop_candidates` | every iPHoP candidate host genus with its score (`iphop_candidate_count` of them); `iphop_shared_lineage` is the ranks all candidates agree on |
| `imgvr_uvig` | designated best IMG/VR target (the subject of the highest-scoring single HSP), with its identity, coverage, e-value and lineage columns. `imgvr_qcov`/`imgvr_scov` (fractions, 0 to 1) over all HSPs with that subject: from a search with `btop`, the distinct vOTU/subject bases of the counted alignment columns (the same columns as `imgvr_pident`, since audit V42) over the vOTU/subject length; from a stored search without `btop`, the merged spans of the HSPs. `imgvr_pident` over all HSPs with that subject: from a search with `btop` (runs since decision B4-D15), identical / counted alignment columns, HSPs by bitscore, length, qstart, sstart and a column counted only when neither its query nor its target base was counted before (gap columns count as non-identical); from a stored search without `btop`, each HSP's identity weighted by the query bases it adds (each query base once, identity within an HSP taken as even, target bases may count twice) |
| `imgvr_identity_method` | which rule measured `imgvr_pident`, `imgvr_qcov`, `imgvr_scov` (and the qualifying flags): `unique_columns` (the hit table has `btop`) or `query_side_bases` (a stored search without `btop`, for example one reused by `extend` from a run before B4-D15); empty without an IMG/VR hit |
| `imgvr_qcov_hsp_union` | merged span of all HSPs with the designated target on the vOTU (fraction, 0 to 1), with `imgvr_scov_hsp_union` on the subject; equal to `imgvr_qcov`/`imgvr_scov` for a search without `btop`, at least as large with `btop`, where a vOTU region aligned to subject bases already counted widens the span but not `imgvr_qcov`. Reported for comparison (audit V42); no threshold or flag reads it; empty without an IMG/VR hit |
| `imgvr_best_target_qualifies` | `true` when the designated best target reaches `taxonomy_consensus.imgvr_identity_percent` and `imgvr_query_coverage_percent` (defaults 95 and 85), else `false`; empty without an IMG/VR hit |
| `imgvr_any_target_qualifies` | `true` when any IMG/VR target reaches both thresholds, measured like the designated one; `imgvr_qualifying_target_count` of them, `imgvr_qualifying_uvig` the one with the highest single HSP |
| `checkv_quality` | CheckV quality of the representative, with completeness and contamination |
| `consensus_source` | which tool the consensus taxonomy came from, with `consensus_confidence`: `IMGVR_strict` when the designated best IMG/VR target reaches both thresholds and has a lineage, else `geNomAD` when geNomad names a class, else `PhaBOX2` when PhaBOX names a family, else `unclassified`. A priority, not a depth comparison: geNomad's class wins over a PhaBOX family. Since decision B4-D10 a geNomad call without a family takes PhaBOX's family when PhaBOX's lineage names the same class (`phabox_family_check` `taken`); `consensus_source` stays `geNomAD`, the other ranks stay geNomad's and the genus becomes `FAMILY_Unclassified`. Otherwise the consensus family is `CLASS_Unclassified` |
| `consensus_family_source` | the tool whose family `consensus_family` is: `IMGVR_strict`, `geNomAD`, `PhaBOX2` (also when it filled in a geNomad call) or `none` when the consensus names no family |
| `phabox_family_check` | for a `geNomAD` consensus without a geNomad family and with a PhaBOX family: `taken` (same class, and the same order where both name one), `class_conflict`, `phabox_no_class` or `genomad_no_class` (no class to check, not taken), `order_conflict` (not taken); empty otherwise |
| `consensus_rank` | lowest rank the consensus taxonomy names (`X_Unclassified` names nothing); `consensus_finer_rank_sources` lists the other usable sources that name a lower rank, as `SOURCE:rank` |
| `crispropendb_host` | CrisprOpenDB host (parallel evidence; never part of the consensus) |

DRAM-v gene counts of `annotation.tsv` (from the flag-corrected DRAM-v table, before any
`amg_evidence` carrier exclusion). The three sets are nested: flagged contains metabolic contains AMG.
<!-- columns: modules/viral_annotation/scripts/native_tables.py -->

| Column | Meaning |
|---|---|
| `dramv_gene_count` | DRAM-v genes on the vOTU |
| `dramv_flagged_gene_count` | genes with a DRAM-v flag other than `F` alone (the AMG candidates of `amg_evidence`); `dramv_amg_flags` lists their flag strings |
| `dramv_metabolic_gene_count` | genes with the metabolic flag `M`, whatever their other flags |
| `dramv_amg_gene_count` | genes counted as AMG: `M` and none of `A`, `V`, `P`, `T` (as `counted_as_amg_gene` in `genes.tsv`); before 2026-11-19 this column counted the flagged genes |
| `dramv_ko_count` | distinct KEGG orthologs (KOs) on the vOTU's DRAM-v genes: a gene whose `ko_id` names two KOs (`K00001,K00002`) adds both, a KO on several genes counts once, a gene without a KO adds none. The KEGG tables of `functional_summary` read the KOs of `dramv_ko_ids` the same way. Before 2026-11-20 a whole `ko_id` cell counted as one KO (audit V45) |
| `dramv_ko_ids` | those KOs, sorted and joined with `;`; before 2026-11-20 the distinct `ko_id` cells (a two-KO cell kept its comma). The gene-level `ko_id` stays as DRAM-v wrote it in the DRAM-v and `amg_evidence` gene tables |

`abundance.tsv`: the abundance matrices in long form, every vOTU x sample pair including zeros
(key `sample_id` + `votu`), plus any sample metadata columns that were supplied.
<!-- columns: workflow/scripts/lib/abundance_table.py -->

| Column | Meaning |
|---|---|
| `sample_id` | sample |
| `votu` | vOTU |
| `count` | as in `votu_counts_breadth_filtered.tsv` of the default policy (or `imports.counts`) |
| `tpm` | as in `votu_tpm.tsv` of the default policy (or `imports.tpm`) |
| `rpkm` | as in `votu_rpkm.tsv` of the default policy (or `imports.rpkm`) |
| `mean_depth` | as in `votu_mean_depth.tsv` of the default policy (or `imports.mean_depth`) |

All four values of a row come from one abundance set: the four matrices of viral_abundance's default
policy, or the four of `result_summary.imports`. A configuration that imports some of the four stops
at `check` and `plan` with CFG022 (since 2026-11-20, audit V48; before, the missing ones were taken
from viral_abundance, so one row could join an imported TPM with the run's own counts, RPKM and
depth), and the summary refuses matrices of which some lie in this run and others outside it.
`status.json` names the set: `abundance` (`completed`, or `disabled` without matrices),
`abundance_origin` (`this_run`: viral_abundance's default policy; `imported`) and `abundance_policy`
(the policy as its folder's `status.json` records it, for example `primary`; `explicit` for imported
matrices, as amg_evidence names a matrix it is given). Its `state` is `completed`, or
`empty_candidates` for an empty catalog; `lifestyle` and `host` are `completed` when their tables
were computed, `empty_candidates` when their sources were selected but there was no row, and
`disabled` otherwise.

`sources.tsv`: one row per source of the summary (key `source`): the tools of `TOOL_state`,
`imgvr_metadata`, `contamination_flags`, and since 2026-11-20 the four abundance matrices `counts`,
`tpm`, `rpkm`, `mean_depth`.
<!-- columns: modules/result_summary/scripts/compatibility_view.py -->

| Column | Meaning |
|---|---|
| `source` | source name |
| `state` | as `TOOL_state` above (the four matrices: `completed` or `disabled`) |
| `path` | the file read; empty when `disabled` |
| `origin` | `this_run` (a producer of this run, with its state), `imported` (an explicit import, for example `result_summary.imports` or a DRAM-v table another module imports), empty when `disabled`; new on 2026-11-20 |

### Diversity (`results/viral_diversity/alpha.tsv`)

One row per sample (key `sample`), from the relative abundance of the TPM matrix of the chosen policy
(`viral_diversity.policy`; `default` is `viral_abundance.default_policy`).
<!-- columns: modules/viral_diversity/scripts/compute.py -->

| Column | Meaning |
|---|---|
| `sample` | sample |
| `observed_votus` | vOTUs with abundance above 0 |
| `shannon` | Shannon index, natural log |
| `simpson` | Gini-Simpson index, 1 - sum of squared proportions |
| `total_abundance` | row total before normalisation |
| `state` | `not_applicable` when the sample has no abundance |

### vOTU flags (`results/contamination_flags/votu_flags.tsv`)

One row per vOTU (key `votu`). Flags inform; they never remove a vOTU.
<!-- columns: modules/contamination_flags/scripts/flags.py -->

| Column | Meaning |
|---|---|
| `votu` | vOTU |
| `genomad_chromosome_score` | geNomad chromosome score (with virus and plasmid scores) |
| `ribosomal_protein_genes` | DRAM-v genes matching the ribosomal-protein pattern |
| `likely_bacterial` | `true`, `false` or `unresolved` |
| `plasmid_like` | `true`, `false` or `unresolved` |
| `reason` | why the flags were set |

### AMG candidates (`results/amg_evidence/genes.tsv`)

One row per DRAM-v auxiliary gene candidate (key `scaffold` + `gene_position`).
<!-- columns: modules/amg_evidence/scripts/build_joint_amg_evidence.py -->

| Column | Meaning |
|---|---|
| `scaffold` | vOTU carrying the gene |
| `gene_position` | gene number on the vOTU, with `start_position`, `end_position` (bp) |
| `amg_flags` | DRAM-v flags after the A/T correction |
| `auxiliary_score` | DRAM-v auxiliary score (1 to 3 count as high confidence) |
| `ko_id` | KEGG ortholog, with `kegg_hit`, `pfam_hits`, `cazy_ids` |
| `max_tpm` | highest TPM of the vOTU across samples, with `mean_tpm` and `sample_count` (samples with TPM above 0), from the matrix `abundance_policy` names |
| `evidence_tier` | `high_confidence` or `review` (gene evidence only; `not_supported` is no longer produced) |
| `review_reason` | why a gene is not high confidence; `checkv_contamination_without_host_coordinates`: its carrier has no CheckV host-region coordinates (`checkv_region` `not_checked` or `no_host_region`) and CheckV contamination above 0, so the gene may lie in a host flank |
| `checkv_region` | `host_region` (overlaps a CheckV host region by at least 1 bp), `viral_region` (on a carrier with a host region, outside it), `no_host_region` (CheckV marked no host region on the carrier) or `not_checked` (no CheckV region table); before 2026-11-19 `host`, `viral` (both of the middle two) and `not_checked` |
| `detected_in_samples` | `true` when the vOTU has TPM above zero in a sample of this run; does not change the tier |
| `counted_as_amg_gene` | `true` with `M` and none of the non-metabolic flags `A`, `V`, `P`, `T`; only these count in `amg_gene_count` |
| `checkv_contamination_state` | the carrier's CheckV contamination: `zero`, `above_zero` or `unknown` (`NA`; an unknown value changes no tier) |
| `abundance_policy` | policy of the TPM matrix `max_tpm`, `sample_count` and `detected_in_samples` come from: `primary`, `strict`, `breadth_filtered`, or `explicit` (`amg_evidence.abundance`); `votu_summary.tsv` has it too, `status.json` gives the file (`abundance`) |
| `positive_samples` | the samples counted in `sample_count`, sorted and joined with `;`; result_summary compares them sample by sample with its own abundance (since 2026-11-20, audit V44) |

### AMG carriers (`results/amg_evidence/carrier_selection.tsv`)

One row per vOTU carrying an AMG candidate gene (key `scaffold`). Written with either `likely_bacterial_carriers` choice; the KEGG summary writes the same sets per vOTU with a KO in `results/functional_summary/kegg/kegg_carrier_selection.tsv` (key `votu`, with `ko_count`).
<!-- columns: modules/amg_evidence/scripts/guarded_evidence.py -->

| Column | Meaning |
|---|---|
| `scaffold` | vOTU |
| `likely_bacterial` | the `contamination_flags` value: `true`, `false`, `unresolved`, or `not_run` without contamination flags |
| `carrier_set` | `included`; `excluded` (flag `true` and `likely_bacterial_carriers: exclude`; its genes are in no AMG table); `unknown` (flag `unresolved` or `not_run`; kept) |
| `candidate_gene_count` | AMG candidate genes on the vOTU, counted before any exclusion |

### MAG catalog (`results/mag_catalog/`)

`candidate_to_representative.tsv`: dRep's membership, one row per selected MAG (key `candidate_id`).
<!-- columns: modules/mag_catalog/scripts/operations.py -->

| Column | Meaning |
|---|---|
| `candidate_id` | selected MAG given to dRep |
| `cluster_id` | dRep secondary cluster; empty when dRep filtered the MAG |
| `representative_id` | representative of that cluster |
| `status` | `representative`, `member` or `dRep_filtered` |
| `filter_reason` | for `dRep_filtered`: `length` (shorter than dRep's `-l` 50,000 bp), `completeness`, `contamination` or `completeness;contamination` (dRep's `-comp`/`-con` on the quality dRep recorded); empty otherwise |

`candidate_to_representative_all.tsv` (candidates collected with `mag_collection` in candidates mode):
one row per candidate, including those quality selection rejected (key `candidate_mag_id`).
<!-- columns: workflow/scripts/mag/promotion.py -->

| Column | Meaning |
|---|---|
| `candidate_mag_id` | candidate MAG |
| `source_sample` | focus run it came from, with `source_assembly_binding` |
| `secondary_cluster` | dRep secondary cluster, with `representative_mag_id` |
| `status` | `representative`, `redundant` (dRep `member`), `dRep_filtered` or `QC_rejected` |
| `filter_reason` | as in `candidate_to_representative.tsv`; empty for `QC_rejected` |

`mag_quality.tsv`: one row per representative MAG (key `mag_id`), always written with the catalog and copied
by `export`. With `mag_collection` candidates mode it comes from candidate promotion (representatives only,
with candidate and focus provenance); in every other mode it is the quality table the catalog used
(`mag_quality`'s `quality.tsv`, `mag_collection`'s, or the supplied `quality_table`) restricted to the
representatives, columns and values unchanged. A representative with no row in the quality table fails
the rule.
<!-- columns: modules/mag_catalog/scripts/operations.py -->

### MAG abundance (`results/mag_abundance/mag_abundance.tsv`)

CoverM genome per sample on the MAG reference set (`mag_catalog`'s representatives, or `inputs.mags`
without it; every `.fa`, `.fna` and `.fasta` file of that directory, given to CoverM by name since audit
V51, and a sample's table must name each of them once), at CoverM's default thresholds: no read
identity or aligned-fraction filter, and a MAG with less than 10% of its length covered gets 0. Long
form, one row per sample, MAG and metric (key `sample_id` + `mag_id` + `native_metric`); per-sample
native tables are in `{sample}/abundance.tsv`.
<!-- columns: workflow/scripts/integration/mag_deliver.py -->

| Column | Meaning |
|---|---|
| `sample_id` | sample |
| `mag_id` | MAG (CoverM's `Genome`: the genome file name without its `.fa`, `.fna` or `.fasta` suffix), or `unmapped`: CoverM's row for the percentage of the sample's reads not counted as mapped to the reference set |
| `native_metric` | CoverM's column name: `Relative Abundance (%)`, `Mean` or `Covered Fraction`, as selected in `mag_abundance.methods` |
| `value` | relative abundance, percent: the MAG's mean coverage / the sum of the mean coverages of the reference set x the percentage of reads mapped to the set, so MAGs plus `unmapped` sum to 100 per sample (a coverage share, not a share of reads or cells); mean: aligned reads per position, averaged over the genome; covered fraction: 0 to 1 |

### MAG function (`results/mag_annotation/`)

Proteins are predicted and annotated for the MAG set chosen by `mag_annotation.annotated_set`:
`hq_marker_candidate` (default) is the representative MAGs that `mag_quality` labelled
`hq_marker_candidate` (marker-gene quality, not MIMAG HQ), named `representatives_hq_marker_candidate` in
`mag_set`; `all_representatives` is every representative, named `representatives_all`. `orf_status.tsv`
gives `mag_set`, `mags_in_set` and `representatives`, and `interpretation`
(`marker_quality_candidates_only;not_MIMAG_HQ` or `all_representatives;not_MIMAG_HQ`);
`orf_mag_set.tsv` has one row per representative (`annotated` says whether it is in the set). MAG abundance
covers every representative, so a proportion of annotated MAGs is taken over `mags_in_set` (all
representatives when the set is `all_representatives`).

`mag_function.tsv`: one row per protein and function identifier (key `protein_id` + `database` + `annotation`).
<!-- columns: workflow/scripts/integration/mag_deliver.py -->

| Column | Meaning |
|---|---|
| `mag_id` | representative MAG |
| `protein_id` | predicted protein, `MAG__PRODIGAL_ID` |
| `database` | `eggNOG`, `KOfam` or a DIAMOND panel ID |
| `annotation` | the identifier that `annotation_type` names |
| `annotation_type` | `KEGG_KO` (from eggNOG-mapper's `KEGG_ko` column, one row per KO, or a KOfam hit above its profile threshold); `eggNOG_seed_ortholog` (an eggNOG hit without a KO; not a KO); `subject_id` (panel hit) |
| `native_scores` | the tool's other fields as JSON (for eggNOG an object keyed by its column names) |
| `evidence` | `orthology_annotation`, `seed_ortholog_only`, `above_profile_threshold` or `protein_similarity` |
| `mag_set` | the MAG set that was annotated: `representatives_hq_marker_candidate` or `representatives_all` |

`mag_function_status.tsv`: one row per representative MAG and database (key `mag_id` + `database`).
<!-- columns: workflow/scripts/integration/mag_deliver.py -->

| Column | Meaning |
|---|---|
| `mag_id` | representative MAG (every representative, annotated or not) |
| `database` | `eggNOG` and `KOfam` (always listed) and each selected panel |
| `in_mag_set` | `true` when the MAG is in the annotated set |
| `state` | `not_run`, `run_no_hit`, `seed_ortholog_only` (eggNOG hits, none with a KO), `ko_evidence` (at least one KO) or `similarity_hit` (panel hit) |
| `not_run_reason` | `outside_annotated_set`, `tool_not_enabled` or `no_predicted_proteins`; empty when the tool ran |
| `proteins` | proteins predicted for the MAG (0 outside the set) |
| `proteins_with_hit` | proteins with any hit; with `proteins_with_ko`, `proteins_seed_ortholog_only` (eggNOG) and `ko_count` (distinct KOs); `NA` when not run or not applicable |

`mag_function_summary.tsv`: one row per database.
<!-- columns: workflow/scripts/integration/mag_deliver.py -->

| Column | Meaning |
|---|---|
| `database` | as above; `enabled` says whether it ran |
| `mags_in_set` | MAGs in the annotated set, the denominator; `representatives` counts all |
| `ko_evidence` | MAGs of the set in this state; likewise `not_run`, `run_no_hit`, `seed_ortholog_only`, `similarity_hit` |
| `fraction_with_hit` | MAGs of the set with any hit / `mags_in_set`; `NA` when the database did not run |
| `fraction_with_ko` | MAGs of the set with a KO / `mags_in_set` (eggNOG and KOfam; `NA` for panels) |

### AMG KO summary (`results/result_summary/extensions/amg_ko_summary.tsv`)

One row per single KO and evidence tier (key `ko_id` + `evidence_tier`) with at least one gene of
`genes.tsv` that has `counted_as_amg_gene` `true`; the carriers, samples and TPM of a row come from
those AMG genes only. A KO carried in a tier only by candidates with a non-metabolic flag has no row
there; the candidates stay listed in `genes.tsv`. `amg-summary_status.json` gives `ko_genes_in_summary`
and `ko_genes_not_counted_as_amg` (genes with a KO on either side), `abundance_policy` and
`abundance_check` (see the carrier and host tables below).
<!-- columns: modules/amg_summary/scripts/amg_tables.py -->

| Column | Meaning |
|---|---|
| `ko_id` | one KEGG ortholog; a gene with several KOs (`K00001,K00002`) counts for each |
| `evidence_tier` | `high_confidence` or `review`; every number of the row comes from genes of this tier |
| `gene_count` | every gene of `genes.tsv` in this tier with this KO, candidates with a non-metabolic flag included (from 2026-11-19; it equalled `amg_gene_count` before) |
| `amg_gene_count` | genes in this tier with this KO and `counted_as_amg_gene` `true` |
| `scaffold_count` | distinct carrier vOTUs of the AMG genes |
| `max_tpm_across_samples` | highest TPM of those carriers in any sample |
| `positive_sample_count` | samples in which at least one of those carriers has TPM above 0 |
| `abundance_policy` | as in `genes.tsv`: the matrix the TPM and samples come from |

### AMG carrier and host tables (`results/result_summary/extensions/`)

Every AMG table of `result_summary` takes detection, positive samples and maximum TPM from the TPM
matrix `amg_evidence` read, and names its policy in `abundance_policy` (copied from `genes.tsv`;
`not_recorded` for a gene table written before the column existed). `result_summary` bound to another
matrix stops at `check` with CFG020, and the summary refuses a gene table whose `max_tpm`, `mean_tpm`
or `sample_count` differ from its own abundance, or, since 2026-11-20 (audit V44), whose
`positive_samples` of a carrier are not the samples in which the summary's abundance has TPM above 0.
`abundance_check` (after `abundance_policy`, in `amg_tier_summary.tsv`, `amg_ko_summary.tsv`,
`amg_carrier_abundance.tsv` and `amg_host_summary.tsv`, and in each extension's status) says how far
the comparison went: `per_sample` (the gene table names its positive samples), `aggregate_only` (a gene
table without `positive_samples`, from an earlier release or another workflow: only the three numbers
were compared, which two matrices that put a carrier in different samples can share, so the
positive-sample counts are the summary's own) or `not_checked` (no gene, or for `amg_host_summary.tsv`
no abundance). `amg_tier_summary.tsv` (one row per vOTU with an AMG candidate, key `scaffold`) and
`amg_carrier_abundance.tsv` (one row per such vOTU and sample) end in `abundance_policy` and
`abundance_check`.

`amg_host_summary.tsv`: one row per vOTU carrying at least one gene counted as AMG (key `votu`); a vOTU
whose candidates all carry a non-metabolic flag (only `T`, `V`, `A` or `P`, or no `M`) has no row
(before 2026-11-19 every vOTU of `genes.tsv` had one).
<!-- columns: workflow/scripts/summary/source_branches.py -->

| Column | Meaning |
|---|---|
| `candidate_host` | the consensus host genus of `host_consensus.tsv`; empty without one |
| `consensus_status` | as in `host_consensus.tsv` |
| `amg_evidence` | `counted_as_amg_gene` (was `present_in_amg_input`) |
| `amg_gene_count` | genes of the vOTU counted as AMG |
| `best_evidence_tier` | `high_confidence` when one of those genes is, else `review` |
| `detected_in_samples` | from `genes.tsv` (TPM above 0 in a sample of the matrix `abundance_policy` names) |
| `positive_sample_count` | `sample_count` of `genes.tsv` |
| `max_tpm_across_samples` | `max_tpm` of `genes.tsv` |
| `abundance_policy` | as in `genes.tsv` |

### KEGG categories (`results/functional_summary/kegg/`)

vOTU-level KO evidence (DRAM-v and eggNOG KOs united per vOTU) mapped to KEGG pathways, modules and
BRITE entries. Values are carrier vOTU DNA abundance, not gene abundance, expression or module
completeness: one KO places its carrier in a module.

`kegg_LAYER_tpm.tsv` and `kegg_LAYER_mapped_reads.tsv` (LAYER `pathway`, `module`, `brite`): one row
per target (first column the target ID, then `name`), one column per sample. A cell is the sum over
the vOTUs with at least one KO in the target, each vOTU once however many of its KOs map there. A vOTU
in several targets is in each of their rows, so summing a column of the matrix counts it once per
target and is not a total; `NA` marks an unknown carrier value or, for TPM, a sample whose catalog
TPM is missing or zero.

`kegg_aggregation_manifest.json` `state` (since 2026-11-20, audit V34) is a public result state:
`completed`; `no_hits` when the KO sources ran and found no KO; `filtered_all` when every KO carrier
was excluded (`likely_bacterial_carriers: exclude`); `empty_candidates` for a catalog without
representatives; `unavailable` when no KO source ran (DRAM-v and eggNOG `disabled` in the master
table), which is not a zero-hit result. In each case but `completed` the matrices and the detail table
are header-only; before, an empty catalog and a master table without a KO source stopped the step.

`kegg_layer_totals.tsv`: one row per layer and sample (key `layer` + `sample`); each carrier vOTU
counts once. Header-only for `empty_candidates` and `unavailable` (no carrier count is known); after
a search without a KO (`no_hits`) the rows give 0 carriers.
<!-- columns: modules/functional_summary/scripts/aggregate_kegg_modules.py -->

| Column | Meaning |
|---|---|
| `layer` | `pathway`, `module` or `brite` |
| `sample` | sample |
| `carrier_votu_count` | vOTUs with a KO in at least one target of the layer (detected in the sample or not) |
| `multi_target_carrier_count` | of these, vOTUs in two or more targets of the layer |
| `unique_carrier_tpm` | sum of these vOTUs' TPM in the sample, each once (`NA` as in the matrices) |
| `unique_carrier_mapped_reads` | the same for mapped reads |

`kegg_ko_pathway_module_brite_detail.tsv`: one row per sample, vOTU, KO and target (key all four plus
`layer`); the evidence behind the matrices, never summed.
<!-- columns: modules/functional_summary/scripts/aggregate_kegg_modules.py -->

| Column | Meaning |
|---|---|
| `sample` | sample |
| `votu` | carrier vOTU |
| `ko` | one KO of the vOTU |
| `source` | annotation source(s) of the KO: `DRAM-v`, `eggNOG` or both |
| `layer` | `pathway`, `module` or `brite` |
| `target` | target the KO maps to (pathway `ko` IDs written as `map`) |
| `target_name` | name of the target in the mapping snapshot |
| `votu_tpm_repeated` | the vOTU's TPM in the sample, repeated on every KO and target row of the vOTU |
| `votu_mapped_reads_repeated` | the vOTU's mapped reads in the sample, repeated likewise |

### Host evidence (`results/result_summary/extensions/`)

`host_evidence.tsv`: one row per vOTU, source and host string (key `votu` + `source` +
`candidate_host`); iPHoP, PhaBOX2 and IMG/VR rows can enter the consensus, CrisprOpenDB rows never do.
<!-- columns: workflow/scripts/summary/source_branches.py -->

| Column | Meaning |
|---|---|
| `source` | `iphop`, `phabox2`, `imgvr` or `crispropendb` |
| `candidate_host` | the host string as the tool wrote it |
| `native_genus` | the genus in that string as written (`Pseudomonas_E`, `Candidatus Pelagibacter`); empty when the string names no genus |
| `candidate_genus` | the genus compared across tools: `native_genus` without a GTDB suffix (`_A`, `_E`) or `Candidatus` |
| `genus_normalisation` | `none`, `gtdb_suffix_removed` and/or `candidatus_removed` |
| `counted_in_consensus` | `true` when the row has a genus and is not CrisprOpenDB |

`host_consensus.tsv`: one row per vOTU (key `votu`); the last column, `support_scope`, is
`single_source`, `multiple_sources` or `no_candidate` from `source_count`.
<!-- columns: workflow/scripts/summary/source_branches.py -->

| Column | Meaning |
|---|---|
| `candidate_host_consensus` | the compared genus when every counted candidate gives the same one |
| `consensus_status` | `supported` (one genus), `conflicting` (two or more), `insufficient_evidence` (no genus) |
| `source_count` | tools with a counted candidate; one tool's host written two ways counts once |
| `candidate_count` | counted candidate records (IMG/VR `imgvr_host` and `imgvr_host_taxonomy` are two) |
| `native_genera` | `source:native_genus` of every counted candidate |
| `native_genus_agreement` | for one compared genus: `identical` when the native names are that genus, `after_normalisation` when they agree only once suffixes or `Candidatus` are dropped (`Pseudomonas_E` and `Pseudomonas`, two GTDB genera); empty otherwise |

### Virus-MAG links (`results/mag_virus_integration/`)

A link (edge) is a genome-level iPHoP prediction of a vOTU to one of this study's MAGs: a sequence
association made once for the whole study, not detection in a sample and not evidence of infection.
A prophage of the MAG, or a vOTU assembled from the MAG's own reads, can make a prediction depend on
the MAG itself; this is not assessed. `deliverables.tsv` gives each table's row count (`rows`). When
the study has no representative MAG (QC kept none), the tables built from MAGs are header-only and
`deliverables.tsv` gives them `status` `empty_candidates` (otherwise `computed`); `mag_matrix.tsv` has no
rows and the `status` of `matrix.provenance.json` and `join.provenance.json` is `empty_candidates`.

`virus_mag_edges.tsv`: one row per unique link (key `virus_id` + `mag_id`); count links here.
<!-- columns: workflow/scripts/integration/integrate_mag_virome.py -->

| Column | Meaning |
|---|---|
| `virus_id` | vOTU |
| `mag_id` | representative MAG |
| `taxonomy` | the MAG's taxonomy |
| `prediction_records` | iPHoP rows that gave this link |
| `sample_rows` | rows of this link in `virus_mag_by_sample.tsv` (records x samples) |
| `samples_virus_detected` | samples with vOTU TPM above 0 |
| `samples_mag_detected` | samples with MAG relative abundance above 0 |
| `samples_co_detected` | samples with both; co-detection is not host support |

`virus_mag_by_sample.tsv`: every link in every sample (key `virus_id` + `mag_id` + `sample_id`),
including samples where neither side was detected; for comparing abundances, not for counting links.
<!-- columns: workflow/scripts/integration/integrate_mag_virome.py -->

| Column | Meaning |
|---|---|
| `sample_id` | sample |
| `virus_tpm` | the vOTU's TPM in the sample |
| `mag_relative_percent` | the MAG's CoverM relative abundance in the sample, percent |
| `sample_detection` | `both_detected`, `virus_only`, `mag_only` or `neither_detected` (above 0) |
| `mag_ko_count` | distinct KO IDs of the MAG in `mag_function.tsv` (`annotation_type` `KEGG_KO`: eggNOG-mapper `KEGG_ko` or KOfam above threshold; a KO found by both counts once) |
| `mag_other_annotation_count` | distinct (`database`, `annotation`) pairs of the other types: eggNOG seed orthologs of hits without a KO, panel subjects; never KOs |
| `mag_function_count` | distinct (`database`, `annotation`) pairs of every type (a KO from eggNOG and from KOfam counts twice); use `mag_ko_count` for KOs |
| `function_status` | `ko_evidence` (at least one KO); `seed_ortholog_or_similarity_only` (annotations, none a KO); `run_no_hit` or `not_run` (no annotation; from `mag_function_status.tsv`: a database ran for the MAG without a hit, or none ran for it); `no_annotations_or_not_assessed` when the function table was supplied without that status table |

`mag_function_evidence.tsv` lists the MAG function identifiers the join read. Its key is
`mag_id` + `database` + `annotation` + `annotation_type`.
<!-- columns: workflow/scripts/integration/mag_function_input.py -->

| Column | Meaning |
|---|---|
| `mag_id` | representative MAG |
| `annotation_type` | as in `mag_function.tsv`: `KEGG_KO`, `eggNOG_seed_ortholog` or `subject_id` |

### Functional panels (`results/functional_annotation/summary/functional_database_summary.tsv`)

One row per selected DIAMOND panel (key `database`). Counts are hit rows of a protein-similarity screen,
not gene calls of the source database. Per-hit rows are in `functional_hits_detail.tsv` (`strict` 1 or 0);
HMM profile searches have their own tables under `results/functional_annotation/hmm/` (below).
<!-- columns: modules/functional_summary/scripts/summarize.py -->

| Column | Meaning |
|---|---|
| `database` | panel (database ID) |
| `status` | `completed`, or `no_query_sequences` with counts `NA` |
| `hit_rows` | similarity hits: the best hit per protein passing `search_filter` |
| `strict_hit_rows` | similarity hits that also meet `strict_rule`, with `strict_unique_proteins` |
| `search_filter` | the DIAMOND filter the search applied (E-value, identity, query and subject cover), from its `status.tsv`; `not_recorded` for a search written before this column |
| `strict_rule` | identity >= 60% and query and subject coverage (`qcovhsp`, `scovhsp`) >= 70%, the original study's subset |

### HMM profile searches (`results/functional_annotation/hmm/`)

`DATABASE.status.tsv` (one row per search, written by `run_hmm_profile.py`), `DATABASE.tbl` (hmmsearch's own
`--tblout`), `summary/DATABASE.tsv` (one row per reported hit, key `database` + `target` + `query`) and
`profile_panel_manifest.tsv` (one row per selected profile database, key `profile`). Every row is a
*similarity hit*: it passed the threshold the search recorded, which is hmmsearch's default reporting
threshold (E-value at most 10) unless `hmm_gathering_cutoff` is on. Without the gathering cutoff a hit is not
a family assignment. The ResFinder branch (`functional_annotation/resfinder/hits.tsv`, headerless blastn
output) is likewise a list of similarity hits at E-value at most 1e-5, not ResFinder gene calls.
<!-- columns: modules/functional_summary/scripts/summarize.py -->

| Column | Meaning |
|---|---|
| `reporting_threshold` | (manifest, and status) the threshold that produced the rows: hmmsearch's default E-value <= 10, or `hmmsearch --cut_ga` (each profile's gathering cutoff on sequence and domain scores); `not_recorded` for a search written before this column |
| `family_assignment` | (manifest, and status) `none` when no cutoff was applied, so a hit is not a family assignment; with the gathering cutoff, the profile database's own family threshold was applied |
| `gathering_cutoff` | (manifest, and status) `applied` when `modules.functional_annotation.hmm_gathering_cutoff` was true for the search, `not_applied` otherwise, `not_recorded` for an earlier search. Default `false`: default results do not change |
| `report_term` | `similarity_hit (reporting_threshold); not a family assignment`, or, with the cutoff applied, `similarity_hit (reporting_threshold); meets the profile's gathering cutoff (--cut_ga)` |

With the setting on, every profile of every selected database must carry a GA line; otherwise the run stops
with `CFG019` before any search (and the search script checks again when the file was not readable at planning).

### Kraken2 sample totals (`results/microbial_profiles/kraken2/kraken2_sample_totals.tsv`)

One row per sample (key `sample_id`): the denominators of the Kraken2 counts, in the same unit. With
`--paired` (the rule's mode) every count is a read pair; `kraken2_taxonomy_table.tsv` values divided by
`total_fragments` give the proportions Kraken2 reports as `percent`.
<!-- columns: modules/microbial_profiles/scripts/kraken_summary.py -->

| Column | Meaning |
|---|---|
| `sample_id` | sample |
| `count_unit` | `read_pairs` (paired mode); also a column of `kraken2_report_merged.tsv` |
| `total_fragments` | all pairs of the sample: `unclassified` + `classified` |
| `unclassified` | pairs Kraken2 left unclassified (clade of `U`, taxid 0) |
| `classified` | pairs under the root (clade of `R`, taxid 1) |
| `rank` | the rank of the wide table (`kraken_taxonomy_rank`) |
| `rank_clade_total` | sum of the clade counts at that rank (clades of one rank do not overlap) |
| `below_rank_or_unassigned` | `total_fragments` - `rank_clade_total`: pairs not assigned at or below that rank |

### ICTV join (`results/reference_annotation/ictv/joined.tsv`)

The supplied table's columns, then the ICTV table's columns prefixed `ictv__`, then three match columns.
One row per supplied row and matching ICTV row (a row with several matches repeats; one without keeps
empty `ictv__` fields). An ICTV key cell listing several accessions (segments, `L: KX852316; M:
KX852317` or `MK000001, MK000002`) is matched by each of them as well as by the whole cell (audit V24).
<!-- columns: workflow/scripts/extensions/reference_tools.py -->

| Column | Meaning |
|---|---|
| `ictv_match` | `exact` (identical key or identical accession of a split cell), `accession_without_version` (the same accession, unversioned on one side), `other_version` (the same accession, another version), `none` |
| `ictv_match_count` | ICTV rows that matched the key (each row once, however many of its accessions matched) |
| `ictv_matched_accession` | the accession of the ICTV cell that matched: the whole cell for a single key, the segment accession for a split cell, several joined by `;` when more than one accession of one cell matched |

### HUMAnN joined tables (`results/microbial_profiles/humann/table_structure.tsv`)

One row per joined table (key `table`). The joined tables keep HUMAnN's values and stratified rows.
<!-- columns: modules/microbial_profiles/scripts/profile_merge.py -->

| Column | Meaning |
|---|---|
| `table` | `genefamilies_joined.tsv`, `pathabundance_joined.tsv` or `pathcoverage_joined.tsv` |
| `value_unit` | `RPK`, `RPK-based pathway abundance` or `coverage fraction (0 to 1)` |
| `samples` | sample columns |
| `unstratified_rows` | rows without `\|`: per-feature community values |
| `stratified_rows` | rows `FEATURE\|taxon`: contributions that split the unstratified row; never add them to it |
| `sum_rule` | how to total a sample: unstratified rows only |
