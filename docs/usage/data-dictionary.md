---
description: "Use these tables for downstream analysis; everything else under RUN/results/ is evidence, audit or intermediate output."
---
# Data dictionary of the main result tables

Use these tables for downstream analysis; everything else under `RUN/results/` is evidence,
audit or intermediate output ([where files are](outputs.md)). All paths are relative to the run
directory. Columns are listed as the producing script writes them; `tests/test_data_dictionary.py`
fails if a listed column disappears from that script.

## How the tables join

One identifier names a vOTU everywhere: `representative_id` (catalog) = row label `vOTU`
(abundance matrices) = `votu` (summary tables, flags) = `scaffold` (AMG genes). Samples are the
`sample` IDs of `samples.tsv`: column headers of the matrices, `sample_id` or `sample` elsewhere.

## vOTU catalog (`results/viral_catalog/`)

`representatives.fna` holds one sequence per vOTU; its FASTA ID is the vOTU identifier.

`membership.tsv`: one row per catalog input sequence (key `member_id`).
<!-- columns: workflow/scripts/catalogs/build_catalog.py -->

| Column | Meaning |
|---|---|
| `representative_id` | vOTU the sequence belongs to (its centroid) |
| `member_id` | catalog-wide sequence ID (`joint_id` in `members.tsv`) |

`members.tsv`: where each catalog input sequence came from (key `joint_id`).
<!-- columns: workflow/scripts/catalogs/build_catalog.py -->

| Column | Meaning |
|---|---|
| `joint_id` | catalog-wide sequence ID |
| `sample_id` | sample whose candidates contained the sequence |
| `original_id` | ID in that sample's candidate FASTA |
| `original_description` | rest of the original FASTA header |
| `length` | sequence length, bp |
| `sequence_sha256` | SHA-256 of the sequence |
| `source_fasta` | file the sequence was read from |

## Abundance (`results/viral_abundance/`)

Matrices have one row per vOTU (first column `vOTU`) and one column per sample. A vOTU counts in
a sample only where at least `min_reference_coverage_percent` (default 90) of its length is
covered; otherwise every matrix holds 0 for that pair.

| File | Value per vOTU and sample |
|---|---|
| `votu_counts_breadth_filtered.tsv` | mapped reads (samtools idxstats; each mate counts) |
| `votu_tpm.tsv` | (count / length in kb) / sum of that ratio over the sample's vOTUs x 10^6 |
| `votu_rpkm.tsv` | count x 10^9 / (sample's retained mapped reads x length in bp); the denominator is reads retained after the breadth filter, not the sequenced library |
| `votu_mean_depth.tsv` | mean depth over the representative (samtools coverage) |
| `votu_reference_breadth_percent.tsv` | percent of the representative covered, before the filter |
| `unfiltered/votu_raw_mapped_reads.tsv` | mapped reads before the filter (audit only) |

`sample_mapping_summary.tsv`: one row per sample (key `sample_id`).
<!-- columns: workflow/scripts/abundance/breadth_filtered.py -->

| Column | Meaning |
|---|---|
| `sample_id` | sample |
| `raw_mapped_reads_to_catalog` | reads mapped to any representative |
| `retained_mapped_reads` | reads on vOTUs that pass the breadth filter (the RPKM denominator) |
| `raw_detected_votu` | vOTUs with at least one mapped read |
| `retained_votu` | vOTUs passing the breadth filter |
| `min_reference_coverage_percent` | the breadth floor used |

## Cross-tool summary (`results/result_summary/`)

`annotation.tsv`: one row per vOTU (key `votu`). Columns come in groups; a tool that did not
run leaves its columns empty and says so in `TOOL_state`.
<!-- columns: workflow/scripts/summary/build.py -->

| Column | Meaning |
|---|---|
| `votu` | vOTU identifier |
| `length` | representative length, bp |
| `cluster_member_count` | catalog sequences in the vOTU |
| `cluster_source_sample_count` | samples contributing members |
| `genomad_lineage` | geNomad taxonomy (also split per rank as `genomad_RANK`) |
| `phabox_lifestyle` | PhaBOX lifestyle call, with `phabox_lifestyle_score` |
| `iphop_host_lineage` | iPHoP host with the highest confidence score, with `iphop_confidence_score` and `iphop_methods` |
| `iphop_candidates` | every iPHoP candidate host genus with its score (`iphop_candidate_count` of them); `iphop_shared_lineage` is the ranks all candidates agree on |
| `imgvr_uvig` | designated best IMG/VR target (the subject of the highest-scoring single HSP), with its identity, coverage, e-value and lineage columns; `imgvr_qcov`/`imgvr_scov` are the merged spans of all HSPs with that subject, `imgvr_pident` weights each HSP's identity by the query bases it adds (each query base once; HSPs by bitscore, length, qstart, sstart). The hit table has no alignment strings, so identity within an HSP is taken as even |
| `imgvr_best_target_qualifies` | `true` when the designated best target reaches `imgvr_identity_percent` and `imgvr_query_coverage_percent` (defaults 95 and 85), else `false`; empty without an IMG/VR hit |
| `imgvr_any_target_qualifies` | `true` when any IMG/VR target reaches both thresholds, measured like the designated one; `imgvr_qualifying_target_count` of them, `imgvr_qualifying_uvig` the one with the highest single HSP |
| `checkv_quality` | CheckV quality of the representative, with completeness and contamination |
| `consensus_source` | which tool the consensus taxonomy came from, with `consensus_confidence`: `IMGVR_strict` when the designated best IMG/VR target reaches both thresholds and has a lineage, else `geNomAD` when geNomad names a class, else `PhaBOX2` when PhaBOX names a family, else `unclassified`. A priority, not a depth comparison: geNomad's class wins over a PhaBOX family (the consensus family is then `CLASS_Unclassified`) |
| `consensus_rank` | lowest rank the consensus taxonomy names (`X_Unclassified` names nothing); `consensus_finer_rank_sources` lists the other usable sources that name a lower rank, as `SOURCE:rank` |
| `crispropendb_host` | CrisprOpenDB host (parallel evidence; never part of the consensus) |

`abundance.tsv`: the abundance matrices in long form, every vOTU x sample pair including zeros
(key `sample_id` + `votu`), plus any sample metadata columns that were supplied.
<!-- columns: workflow/scripts/summary/build.py -->

| Column | Meaning |
|---|---|
| `sample_id` | sample |
| `votu` | vOTU |
| `count` | as in `votu_counts_breadth_filtered.tsv` |
| `tpm` | as in `votu_tpm.tsv` |
| `rpkm` | as in `votu_rpkm.tsv` |
| `mean_depth` | as in `votu_mean_depth.tsv` |

## Diversity (`results/viral_diversity/alpha.tsv`)

One row per sample (key `sample`), from the relative abundance of the TPM matrix of the chosen policy.
<!-- columns: workflow/scripts/diversity/compute.py -->

| Column | Meaning |
|---|---|
| `sample` | sample |
| `observed_votus` | vOTUs with abundance above 0 |
| `shannon` | Shannon index, natural log |
| `simpson` | Gini-Simpson index, 1 - sum of squared proportions |
| `total_abundance` | row total before normalisation |
| `state` | `not_applicable` when the sample has no abundance |

## vOTU flags (`results/contamination_flags/votu_flags.tsv`)

One row per vOTU (key `votu`). Flags inform; they never remove a vOTU.
<!-- columns: workflow/scripts/contamination/flags.py -->

| Column | Meaning |
|---|---|
| `votu` | vOTU |
| `genomad_chromosome_score` | geNomad chromosome score (with virus and plasmid scores) |
| `ribosomal_protein_genes` | DRAM-v genes matching the ribosomal-protein pattern |
| `likely_bacterial` | `true`, `false` or `unresolved` |
| `plasmid_like` | `true`, `false` or `unresolved` |
| `reason` | why the flags were set |

## AMG candidates (`results/amg_evidence/genes.tsv`)

One row per DRAM-v auxiliary gene candidate (key `scaffold` + `gene_position`).
<!-- columns: workflow/scripts/evidence/build_joint_amg_evidence.py -->

| Column | Meaning |
|---|---|
| `scaffold` | vOTU carrying the gene |
| `gene_position` | gene number on the vOTU, with `start_position`, `end_position` (bp) |
| `amg_flags` | DRAM-v flags after the A/T correction |
| `auxiliary_score` | DRAM-v auxiliary score (1 to 3 count as high confidence) |
| `ko_id` | KEGG ortholog, with `kegg_hit`, `pfam_hits`, `cazy_ids` |
| `max_tpm` | highest TPM of the vOTU across samples, with `mean_tpm` and `sample_count` |
| `evidence_tier` | `high_confidence` or `review` (gene evidence only; `not_supported` is no longer produced) |
| `review_reason` | why a gene is not high confidence |
| `checkv_region` | `host` (overlaps a CheckV host region), `viral` or `not_checked` (no CheckV region table) |
| `detected_in_samples` | `true` when the vOTU has TPM above zero in a sample of this run; does not change the tier |
| `counted_as_amg_gene` | `true` with `M` and none of the non-metabolic flags `A`, `V`, `P`, `T`; only these count in `amg_gene_count` |

## AMG carriers (`results/amg_evidence/carrier_selection.tsv`)

One row per vOTU carrying an AMG candidate gene (key `scaffold`). Written with either `likely_bacterial_carriers` choice; the KEGG summary writes the same sets per vOTU with a KO in `results/functional_summary/kegg/kegg_carrier_selection.tsv` (key `votu`, with `ko_count`).
<!-- columns: workflow/scripts/evidence/guarded_evidence.py -->

| Column | Meaning |
|---|---|
| `scaffold` | vOTU |
| `likely_bacterial` | the `contamination_flags` value: `true`, `false`, `unresolved`, or `not_run` without contamination flags |
| `carrier_set` | `included`; `excluded` (flag `true` and `likely_bacterial_carriers: exclude`; its genes are in no AMG table); `unknown` (flag `unresolved` or `not_run`; kept) |
| `candidate_gene_count` | AMG candidate genes on the vOTU, counted before any exclusion |

## AMG KO summary (`results/result_summary/extensions/amg_ko_summary.tsv`)

One row per single KO and evidence tier (key `ko_id` + `evidence_tier`). In both tiers only genes of
`genes.tsv` with `counted_as_amg_gene` `true` count; a candidate with a non-metabolic flag is in no
row and stays listed in `genes.tsv`. `amg-summary_status.json` gives `ko_genes_in_summary` and
`ko_genes_not_counted_as_amg` (genes with a KO on either side).
<!-- columns: workflow/scripts/summary/source_branches.py -->

| Column | Meaning |
|---|---|
| `ko_id` | one KEGG ortholog; a gene with several KOs (`K00001,K00002`) counts for each |
| `evidence_tier` | `high_confidence` or `review`; every number of the row comes from this tier's AMG genes |
| `amg_gene_count` | AMG genes with this KO in this tier (`gene_count` holds the same number) |
| `scaffold_count` | distinct carrier vOTUs of those genes |
| `max_tpm_across_samples` | highest TPM of those carriers in any sample |
| `positive_sample_count` | samples in which at least one of those carriers has TPM above 0 |

## KEGG categories (`results/functional_summary/kegg/`)

vOTU-level KO evidence (DRAM-v and eggNOG KOs united per vOTU) mapped to KEGG pathways, modules and
BRITE entries. Values are carrier vOTU DNA abundance, not gene abundance, expression or module
completeness: one KO places its carrier in a module.

`kegg_LAYER_tpm.tsv` and `kegg_LAYER_mapped_reads.tsv` (LAYER `pathway`, `module`, `brite`): one row
per target (first column the target ID, then `name`), one column per sample. A cell is the sum over
the vOTUs with at least one KO in the target, each vOTU once however many of its KOs map there. A vOTU
in several targets is in each of their rows, so summing a column of the matrix counts it once per
target and is not a total; `NA` marks an unknown carrier value or, for TPM, a sample whose catalog
TPM is missing or zero.

`kegg_layer_totals.tsv`: one row per layer and sample (key `layer` + `sample`); each carrier vOTU
counts once.
<!-- columns: workflow/scripts/evidence/aggregate_kegg_modules.py -->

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
<!-- columns: workflow/scripts/evidence/aggregate_kegg_modules.py -->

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

## Host evidence (`results/result_summary/extensions/`)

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

## Virus-MAG links (`results/mag_virus_integration/`)

A link (edge) is a genome-level iPHoP prediction of a vOTU to one of this study's MAGs: a sequence
association made once for the whole study, not detection in a sample and not evidence of infection.
A prophage of the MAG, or a vOTU assembled from the MAG's own reads, can make a prediction depend on
the MAG itself; this is not assessed. `deliverables.tsv` gives each table's row count (`rows`).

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
