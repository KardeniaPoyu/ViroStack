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

## Viral candidates (`results/viral_detection/<sample>/`, `results/viral_quality/<sample>/`)

Coordinates are 1-based and inclusive, as in CheckV's `START-END/LENGTH`; a whole sequence is 1 to its
length.

`viral_detection/<sample>/sources.tsv`: one row per distinct candidate sequence (key `candidate_id`, the
FASTA ID in `candidates.fna`).
<!-- columns: workflow/scripts/catalogs/merge_candidates.py -->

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
<!-- columns: workflow/scripts/catalogs/quality.py -->

| Column | Meaning |
|---|---|
| `contig_id` | the candidate, or a CheckV viral region `PARENT_N` of it |
| `parent_contig_id` | the candidate CheckV read, with `region_start`, `region_end` and `coordinates` (`START-END/LENGTH`, empty for a whole sequence) |
| `quality_evidence_scope` | whose CheckV row the decision read: `contig`, `parent_single_region` (the parent's row; one viral region) or `region_checkv_rerun` (the region's own row from a second CheckV pass, `region_quality_summary.tsv`; a parent with several viral regions) |
| `checkv_file` | the CheckV `quality_summary.tsv` that row comes from |
| `contamination` | CheckV contamination, % (`NA` when CheckV gave none) |
| `contamination_known` | `false` when `contamination` is `NA`; the thresholds then read 0, so such a row passes the contamination limits (counted in `status.json` `contamination_unknown`) |
| `multi_tool` | `true` when `source_tools` holds more than one tool; with `min_viral_genes: 0` (default) it does not change any decision |
| `exact_tool_count` | tools in `source_tools`; `overlap_tool_count` copies `viral_detection`'s column (`NA` without it) |
| `community_decision` | `keep` or `exclude` for `community.fna`, with `genome_quality_decision` and `reason` |

## vOTU catalog (`results/viral_catalog/`)

`representatives.fna` holds one sequence per vOTU; its FASTA ID is the vOTU identifier.
`status.json` records how pairs were compared: `ani_method` (`unique_columns`, the default, counts every
query and target base of the BLAST alignments at most once; `checkv_anicalc` is CheckV's HSP-length-weighted
identity, kept to reproduce earlier catalogs), `blast_fields` (the BLAST columns, read by name) and, with
`unique_columns`, `pair_ani`: counts of pairs, pairs meeting the thresholds, pairs with trimmed columns,
`order_sensitive_pairs` (pairs another valid HSP order would move across the thresholds), pairs whose
outcome differs from anicalc's, and `audit`, the per-pair audit table in the clustering work directory
(its columns are described in `workflow/scripts/catalogs/pair_ani.py`).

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
| `imgvr_uvig` | best IMG/VR hit, with its identity, coverage, e-value and lineage columns |
| `checkv_quality` | CheckV quality of the representative, with completeness and contamination |
| `consensus_source` | which tool the consensus taxonomy came from, with `consensus_confidence`: `IMGVR_strict` when the best IMG/VR hit reaches `imgvr_identity_percent` and `imgvr_query_coverage_percent` (defaults 95 and 85), else `geNomAD`, else `PhaBOX2`, else `unclassified` |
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
