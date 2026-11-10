# Module guide

The module parameter files in [config/modules](../../config/modules/) are the primary editable instructions. Modules are selected in the main configuration; tool selection and parameters are local to each module. No module is implicitly enabled to satisfy another module's needs.

| Module family | Inputs and formal purpose | Important boundary |
|---|---|---|
| QC / host filtering / assembly | Paired reads to processed reads and assemblies | No inferred grouping or pooling |
| Viral detection | Assemblies to viral candidates with source-tool evidence | Tool combinations change candidate sets |
| Viral quality / catalog / catalog quality | Candidate evidence tiers, representatives and membership; optional separate CheckV assessment of representatives | Provirus trimming and original sequence mappings matter; representative quality is a separate assessment |
| Viral abundance | Reads mapped to an explicit viral reference | Preserve metric definitions, reference and sample identities |
| Viral annotation | Selected taxonomy/function/lifestyle tools on viral sequences | Unexecuted tools are not negative results |
| MAG construction / quality / catalog | Assemblies and reads to checked, dereplicated genomes | Independent of viral host prediction |
| MAG abundance / annotation | Reads or existing genomes to selected products | Imported MAGs retain explicit genome identity |
| Host prediction | Viral sequences and public/custom host references; optional GTDB tree building for custom references | Prediction is not infection evidence; compatibility evidence records the user’s basis and does not prove compatibility |
| Result summary | Catalog plus explicitly imported or selected producer outputs, source states and descriptive summaries | Preserve native evidence and do not turn unavailable sources into negative results |
| AMG evidence | Flag-corrected DRAM-v annotations, representative CheckV quality and abundance | An annotation and its context do not demonstrate expression or metabolism |
| Functional summary | MGE gene evidence or KEGG aggregation, with explicit selected inputs | Carrier abundance is not gene expression; KEGG results depend on supplied mappings |
| Gene sharing | vConTACT3 3.2.4 against RefSeq 232 prokaryotes, with native outputs and derived summaries | Gene-sharing clusters are separate from taxonomy abundance and host infection |
| Functional annotation | Proteins against selected reference panels | Database evidence levels stay separate |
| Microbial profiles | Appropriate metagenomic reads to selected profiles | Enriched viromes are not complete community samples |
| Reference annotation | PHROGs metadata normalization, envHOGDB MMseqs search, RefSeq viral DIAMOND search, explicit ICTV table join, FAPROTAX taxonomy mapping | PHROGs metadata does not provide search hits; FAPROTAX requires metagenomic assay and a compatible taxonomy table |
| Eukaryotic rRNA | Per-sample barrnap `--kingdom fun` on contigs; optional 18S similarity to an explicit SILVA SSU reference | This is sequence extraction and similarity evidence, not a host-infection or LCA result |
| CRISPR / defense / microdiversity | Explicit assembly, genome or read/reference inputs | Results need their own evidence and parameter interpretation |

All families are engineering candidates until their relevant environment, asset and real-tool gates have passed. See [validation](../development/validation.md). A historical tool execution elsewhere is not a verification receipt for this checkout.

Module-specific implementation details and method exceptions must be documented with the responsible module as they are verified. Do not infer full biological acceptance from the existence of a rule or configuration switch.

PHROGs metadata normalization is available from an explicitly supplied annotation TSV. The source PHROGs similarity search was a stub and remains unimplemented; metadata are not hits. Bracken is not supported by the current microbial-profile interface; do not infer Bracken results from Kraken2 output.

DRAM 1.4.6 never sets the `A` (cell-entry CAZy) flag and loses `T` (transposon) when PFAM descriptions are absent. Before any use, `dramv_flag_correction` re-derives only those two flags from DRAM's own `CELL_ENTRY_CAZYS` and `TRANSPOSON_PFAMS`, adding and never removing flags; M/K/E are not recomputed. Downstream rules read `results/viral_annotation/dramv/annotations.tsv` (or `work/dramv_import/annotations.tsv` for one imported table); `native.tsv` and the per-row `amg_flags_native` keep DRAM's values, and `flag_correction/` records per-flag counts and gained genes. `pfam_description_form: bare` in its status warns that DRAM ran without PFAM descriptions, which this correction does not repair for M/K/E. Supplying different DRAM-v tables through `amg_evidence.annotations`, `result_summary.imports.dramv`, `result_summary.extensions.dramv_annotations` or `functional_summary.mge.annotations` is an error. The per-tool `evidence.tsv` keeps DRAM's native record.

The assembly rule passes 80% of its configured `mem_mb` resource, using decimal megabytes, to MEGAHIT as an absolute byte budget. This controls its SdBG construction budget and is not a hard limit on total process RSS; provision the scheduler allocation accordingly.

For viral quality, the source CheckV `evidence_tiers` policy controls community and genome tiers; see the module parameters and decision tables for actual thresholds. The viral abundance module emits primary/strict matrices, `mapping_policy_sensitivity.tsv` and per-sample mapping products including the sorted BAM, index, idxstats, coverage and flagstat. These products describe the selected mapping protocol and do not establish activity.

For custom iPHoP prediction, either supply existing trees with their manifest or set `build_trees: true`. Tree building requires MAGs, a `mag_id`/`taxonomy` table, matching GTDB and iPHoP resource manifests, a configured GTDB release and an outgroup for each represented domain. `compatibility_evidence` is a JSON document containing `gtdb_release`, `database_manifest_sha256` (iPHoP), `gtdb_manifest_sha256`, and a nonempty `basis` supplied by the user. The workflow checks those identities and records the basis; it does not independently establish that the references are biologically or technically compatible. See [host parameters](../../config/modules/host_prediction.yaml).

## Inputs and evidence layers in summaries

| Layer | Supplied or produced information | Interpretation |
|---|---|---|
| Catalog and quality | Representatives and optional `catalog_quality` CheckV results; optional paired member/cluster tables | Quality applies to the assessed sequences; preserve identifiers and membership provenance. |
| Tool evidence | `result_summary` selects enabled producers or explicit native-format imports for geNomad, PhaBOX, IMG/VR, iPHoP, DRAM-v, eggNOG and CheckV | `sources.tsv` records source state; the annotation table retains source-specific fields and records the source and confidence of its taxonomy selection. |
| Abundance and sample metadata | Four matrices (counts, TPM, RPKM and mean depth) are supplied together or obtained from viral abundance; sample metadata comes from the configured table when present | IDs must match. Metadata are supplied by the user; treatment and replicate relationships are not inferred. Lifestyle/host summaries are descriptive. |
| Gene and functional evidence | `amg_evidence` joins DRAM-v, representative CheckV and abundance; `functional_summary` optionally summarizes MGE or KEGG with selected mappings | Evidence and carrier abundance remain computational annotations; neither establishes expression, transfer, infection or causation. |

The migrated source helpers retain their scientific logic with targeted repairs. The KEGG helper's missing argument wiring was repaired in this implementation. This is not a claim that an earlier KEGG run completed or that the migration has demonstrated scientific equivalence. See [validation](../development/validation.md) for remaining gates.

## Kraken2 reports and FAPROTAX

Selecting Kraken2 produces one report per sample, a merged long report and a taxonomy-by-sample wide table. The wide table uses **clade read counts** at exactly one configured `microbial_profiles.kraken_taxonomy_rank` (`D`, `P`, `C`, `O`, `F`, `G` or `S`; default `S`). It does not use direct taxon-only counts, and it is not a 16S OTU table. Subranks such as `S1` remain visible in the long table but are not treated as `S` in the wide table. The selected rank avoids combining parent and child clade counts in the same input.

To use this table with FAPROTAX, explicitly enable Kraken2 and set `reference_annotation.faprotax.taxonomy_source: kraken2`. This does not enable Kraken2 automatically. For an existing compatible taxonomy TSV, keep `taxonomy_source: external` and set `taxonomy_table`. Guild mapping is a taxonomy-based inference, not a direct measurement of metabolic activity.

During migration two defects in the source summary were corrected: indentation is read from the Kraken name field, and the selected rank is actually applied to the wide table. The adapter also rejects empty or malformed reports and duplicate same-sample lineage strings rather than interpreting missing input as zero or silently overwriting a taxon. A valid report with only unclassified reads is retained. Earlier outputs from the source implementation are not thereby reprocessed or validated.

## MetaPhlAn and HUMAnN merged tables

When MetaPhlAn is selected, `microbial_profiles/metaphlan/summary/merged_abundance_table.tsv` joins the selected sample profiles using the native MetaPhlAn merge tool. When HUMAnN is selected, `microbial_profiles/humann/` contains three native joined tables for gene families, pathway abundance and pathway coverage. These joins retain the input values and stratified features; they do not renormalize to relative abundance or TPM. The MetaPhlAn and HUMAnN tools are independent choices, and per-sample files remain available.

## Functional panel summaries

Selected DIAMOND panels produce per-hit detail, database counts, a manifest and an evidence index. The original strict subset requires identity at least 60% and both query and subject coverage at least 70%; it is a protein-similarity screen. Optional evidence labels describe selected databases and do not change search thresholds. A no-query search is `no_query_sequences` with counts `NA`, distinct from a completed search with zero hits. No carrier-vOTU identity is inferred from protein names.

Selected HMM profiles produce per-hit summaries and a manifest. For `hmmsearch --tblout`, the summary identifies the best-domain E-value and score from the corresponding fields. The original source summary mislabeled different tblout fields as domain statistics; the corrected columns here are `best_domain_evalue` and `best_domain_score`. The RefSeq viral summary counts every row of the headerless DIAMOND output, correcting a source audit that treated the first hit as a header. AMRFinder class and gene counts are hit-row summaries, not expression or transfer estimates. Raw tool outputs remain available.

### Collect selected MAGs from multiple focus runs

Enable `mag_collection` with a TSV containing the columns `focus_sample`, `genomes_dir`, and `quality_table`, one row per completed focus run. The two data paths resolve against `project.root`; the manifest path follows the normal project configuration path rules. Each directory must contain exactly the genomes marked `selected` in its quality table. Duplicate MAG IDs across focus runs are rejected, including identical files. Genome files are copied without changing their headers or sequences; `source_mapping.tsv` records the focus, original ID, output ID and SHA256 of the entire FASTA file.

The collection retains the original quality-to-sequence evidence. If a quality table contains a matching `genome_sha256`, the binding is `sha256_verified`. If the source has no hash, `genome_sha256` remains empty, the current file hash is recorded separately as `observed_genome_sha256`, and the binding is `id_only_unverified`. Such records can be collected but cannot be used as quality-verified catalog input until QC is revalidated or genuine prior sequence identity evidence is supplied.

To dereplicate this collection, enable `mag_catalog` with `source: collection`. This explicitly selects the collected genomes and quality table; do not also select `mag_quality`, catalog external genomes/quality, or `inputs.mags` for that catalog. This is a selection of existing quality decisions, not a new quality threshold or a host-prediction request.

Alternatively set `mag_collection.mode: candidates` and use a TSV with `focus_sample`, `genomes_dir`, and `contig_map`. An optional fourth column, `assembly_fasta`, supplies an assembly for a focus row; an empty value retains compatibility with a historical collection. The paths resolve against `project.root`. Each candidate contig sequence is compared by uppercase sequence SHA256 against the supplied assembly, without assuming that contig identifiers were preserved. `source_assembly_binding` is `sequence_membership_verified` only when all candidate sequences occur in that assembly; otherwise it is `not_verified` when no assembly was supplied, and a mismatch fails. This confirms sequence membership in the supplied file, not historical provenance, a unique source sample or an infection. `source_sample` remains a user-declared focus label; downstream sample-origin claims require independent evidence.  Each map must have `contig_id`, `mag_id`, and `dastool_bin` columns. The collected candidate FASTA IDs must exactly match the map; duplicate candidate or contig IDs across focus runs are rejected. This mode preserves the per-candidate source and the full candidate-to-contig mapping, without assigning quality results. Set `mag_quality.source: collection` to assess these candidates and enable `mag_catalog` to dereplicate selected genomes. The catalog additionally publishes a complete candidate audit with `QC_rejected`, `dRep_filtered`, `representative`, or `redundant` status and a copy of the candidate contig map. It also retains `candidate_quality.tsv` and writes `mag_quality.tsv` and `contig_to_bin.tsv` for representatives only, with candidate and focus provenance in the contig table. The `dRep_filtered` label follows the source workflow's existing 50,000 bp input cutoff, not an added quality threshold.
