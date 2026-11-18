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

Each sample's reads are mapped once with BWA-MEM; every policy reads that BAM. A read (each mate of
a pair) counts at most once, through its primary alignment: secondary and supplementary alignments
are not used. Matrices have one row per vOTU (first column `vOTU`) and one column per sample, with
the same file names in each policy's folder. A vOTU counts in a sample only where the policy's
breadth rule holds; otherwise every matrix of that policy holds 0 for the pair.

| Policy | Folder | Reads counted | Breadth rule |
|---|---|---|---|
| `primary` (`default_policy`) | `coverm_primary/` | CoverM 0.8.0 contig mode, identity >= 90 %, aligned >= 75 % of the read, MAPQ >= 0 | CoverM covered fraction >= 0.75 |
| `strict` (if listed) | `coverm_strict/` | identity >= 95 %, aligned >= 75 %, MAPQ >= 10 | covered fraction >= 0.9 |
| `breadth_filtered` (always) | `results/viral_abundance/` itself | every primary alignment (samtools) | samtools coverage percent >= `min_reference_coverage_percent` (90) |

`result_summary`, `amg_evidence`, `functional_summary` and `viral_diversity` (policy `default`)
read the matrices of `viral_abundance.default_policy` (the values above are the module defaults).
The policies divide by different totals, so compare TPM and RPKM within one policy only.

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

Policy `breadth_filtered` (`results/viral_abundance/`):

| File | Value per vOTU and sample |
|---|---|
| `votu_counts_breadth_filtered.tsv` | mapped reads, one per read: the primary alignment only (samtools idxstats of the records `samtools view -F UNMAP,SECONDARY,QCFAIL,DUP,SUPPLEMENTARY` keeps; each mate counts) |
| `votu_tpm.tsv` | (count / length in kb) / sum of that ratio over the sample's retained vOTUs x 10^6; a sample's TPM sums to 10^6 (or 0 when nothing is retained) |
| `votu_rpkm.tsv` | count x 10^9 / (sample's retained mapped reads x length in bp); the denominator is reads retained on the catalog after the breadth filter, not the sequenced library |
| `votu_mean_depth.tsv` | mean depth over the representative (samtools coverage of the same primary records) |
| `votu_reference_breadth_percent.tsv` | percent of the representative covered by the same primary records, before the filter |
| `unfiltered/votu_raw_mapped_reads.tsv` | mapped reads before the filter (audit only) |

`sample_mapping_summary.tsv` of `breadth_filtered`: one row per sample (key `sample_id`).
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
| `count` | as in `votu_counts_breadth_filtered.tsv` of the default policy (or `imports.counts`) |
| `tpm` | as in `votu_tpm.tsv` of the default policy (or `imports.tpm`) |
| `rpkm` | as in `votu_rpkm.tsv` of the default policy (or `imports.rpkm`) |
| `mean_depth` | as in `votu_mean_depth.tsv` of the default policy (or `imports.mean_depth`) |

## Diversity (`results/viral_diversity/alpha.tsv`)

One row per sample (key `sample`), from the relative abundance of the TPM matrix of the chosen policy
(`viral_diversity.policy`; `default` is `viral_abundance.default_policy`).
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
