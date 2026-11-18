---
description: "The mp75-compatible recipe: every setting of the mp75 workflow's frozen configuration, the ViroStack parameter that matches it, and what ViroStack does differently."
---
# The mp75-compatible recipe

`mp75-compatible` copies the method of the mp75 workflow, the project ViroStack was migrated from,
as frozen on 2026-09-08. Use it to start a new project with mp75's method, or to continue a project
that mp75 began:

```bash
python scripts/pipeline.py init --project /data/study-a --recipe mp75-compatible
```

It starts from paired reads and enables every stage ViroStack has an equivalent for: reads, assembly,
viral detection, CheckV, the vOTU catalog, abundance, diversity, annotation, hosts, gene sharing, AMG
evidence, MAGs and the summary tables. Fill `samples.tsv` (`sample`, `read1`, `read2`) and the
databases as `NEXT-STEPS.md` says, then `check` and `plan`. Importing mp75's own Stage 1 outputs
(reads, assemblies, candidates) into such a project is task T1 of the
[hand-over goal](../development/roadmap/goal-mp75-handoff.md); this page is task T2.

The recipe is [`config/recipes/mp75-compatible.yaml`](../../config/recipes/mp75-compatible.yaml). Each
value there names its mp75 source, and `tests/test_recipe_mp75_compatible.py` compares the generated
configuration with the values recorded below, so an edit that drifts from mp75 fails the tests.
Other recipes are not changed by it.

## Sources

The mp75 repository was read on 2026-11-18 (commit `8fb0c28`); nothing in it was changed.

| Key form | File in the mp75 repository |
|---|---|
| `parameters.*`, `versions.*`, `paths.*`, `workflow.*`, `functional_*`, ... | `workflow/config/microplastic_75_config_frozen_20260908.yaml` (the frozen production configuration) |
| `mag.*` | `workflow/config/microplastic_75_mag_p0.yaml` (MAG overlay, appended after the frozen file) |
| `vibrant_shared.*` | `workflow/config/microplastic_75_vibrant_shared.yaml` (VIBRANT 1.2.1 overlay) |
| `scientific_analysis.*` | `workflow/config/microplastic_75_science.yaml` (downstream overlay) |
| `rule NAME ...` | a value written in the command of that rule (`workflow/microplastic_75/rules/*.smk`) or of the script it calls |
| Stage 3 v22 | the 2026-10-08 Stage 3 release recorded in mp75's `docs/operations/2026-10-08-stage3-vcontact3-switch.md` |

Private paths, sample names and accounts of the mp75 configuration are not copied here; databases are
named by their release.

## How to read the tables

- **same**: ViroStack has a parameter or fixed behaviour with the same meaning, and the recipe uses
  mp75's value. Where the value is a path on your system (a database or a lookup table) or a module
  that needs your own databases, the recipe leaves it for you and the note says what to set.
- **different**: ViroStack does this differently and no setting reproduces mp75. Matching it would
  change a module, which this recipe does not do (stop condition of the goal); it is listed instead.
- **not available**: ViroStack has no such step or setting.

Summary: 143 rows; 128 same, 11 different, 4 not available. Of the 11 differences, two are the
controller's Snakemake and Python, one is the VIBRANT version, one RefineM (kept off; the defect that forced it, R18, is fixed), and
seven are steps ViroStack computes differently: clustering CheckV-trimmed proviruses, the DRAM-v flag
correction, vConTACT3 instead of vConTACT2 (which mp75 also adopted later) and four method changes of
the summary tables recorded in the CHANGELOG. The scheduling and bookkeeping keys at the end are not method
settings and are not counted.

## Reads and assembly

| mp75 key | mp75 value | ViroStack module/parameter | value in recipe | status | note |
|---|---|---|---|---|---|
| `parameters.qc.min_length_bp` | 50 | `qc.min_length_bp` | 50 | same | fastp `--length_required` |
| `parameters.qc.qualified_quality_phred` | 20 | `qc.qualified_quality_phred` | 20 | same | mp75 `-q`, the same fastp option |
| `parameters.qc.n_base_limit` | 0 | `qc.n_base_limit` | 0 | same | |
| `parameters.host_decontamination.enabled` | false | `host_filter.enabled` | false | same | |
| `parameters.host_decontamination.reference_fasta` | empty | `host_filter.reference` | null (module off) | same | |
| `parameters.host_decontamination.policy` | passthrough_when_disabled | `host_filter` off | reads go from qc to assembly | same | mp75 linked the QC reads; ViroStack reads them directly |
| `workflow.host_decontamination_policy` | disabled_until_reference_confirmed | `host_filter.enabled` | false | same | |
| `parameters.assembly.tool` | megahit | `assembly` | MEGAHIT 1.2.9 | same | |
| `parameters.assembly.mode` | sensitive | `assembly.k_list` | explicit k-list | same | a label: mp75 passed the k-list, not `--presets` |
| `parameters.assembly.min_count` | 2 | `assembly.min_count` | 2 | same | |
| `parameters.assembly.k_list` | 27,37,47,57,67,77,87,97,107,117,127,137 | `assembly.k_list` | 27,37,47,57,67,77,87,97,107,117,127,137 | same | |
| `parameters.assembly.min_contig_length_bp` | 1000 | `assembly.min_contig_length_bp` | 1000 | same | MEGAHIT `--min-contig-len` |

## Viral detection

| mp75 key | mp75 value | ViroStack module/parameter | value in recipe | status | note |
|---|---|---|---|---|---|
| `parameters.viral_detection.vibrant` | true | `viral_detection.tools.vibrant` | true | same | |
| `parameters.viral_detection.virsorter2` | true | `viral_detection.tools.virsorter2` | true | same | `virsorter run ... all`, default groups and score in both |
| `parameters.viral_detection.deepvirfinder` | true | `viral_detection.tools.deepvirfinder` | true | same | PyTorch protocol, commit 6bc7895 in both; ViroStack's two marked changes stop on a failed prediction and limit threads, they do not change a successful prediction |
| `parameters.viral_detection.virsorter2_min_length_bp` | 1500 | `viral_detection.virsorter2_min_length_bp` | 1500 | same | |
| `parameters.viral_detection.deepvirfinder_min_length_bp` | 2000 | `viral_detection.deepvirfinder_min_length_bp` | 2000 | same | DeepVirFinder `-l` and the candidate filter |
| `parameters.viral_detection.deepvirfinder_score` | 0.7 | `viral_detection.deepvirfinder_score` | 0.7 | same | |
| `parameters.viral_detection.deepvirfinder_pvalue` | 0.05 | `viral_detection.deepvirfinder_pvalue` | 0.05 | same | |
| `rule microplastic_deepvirfinder --batch-size` | 200 | `viral_detection.deepvirfinder_batch_size` | 200 | same | operational: predictions are per sequence |
| `rule microplastic_vibrant (VIBRANT -l)` | not passed (VIBRANT's 1000 bp) | `viral_detection` | not passed | same | |
| `vibrant_shared.version` | 1.2.1 | `viral_detection.vibrant_version` | 1.2.1 | same | VIBRANT 1.2.1 program, HMMs of the 1.0.1 setup, 1.2.1 models: the `vibrant` and `vibrant_models` databases |
| `vibrant_shared.database` | vibrant_production_1.0.1 | `databases.vibrant` | 1.0.1-reference (registry) | same | your path |
| `vibrant_shared.models` | VIBRANT 1.2.1 model files | `databases.vibrant_models` | your path | same | |
| `workflow.candidate_policy` | union_with_source_provenance_then_checkv | `viral_detection` merge, then `viral_quality` | union by SHA-256 with a provenance table | same | the merge script is a port of mp75's |
| `paths.tools.deepvirfinder_script` | dvf.py of the protocol clone | `viral_detection.deepvirfinder_upstream` | null (dvf.py next to the models) | same | ViroStack checks its SHA-256 |
| `paths.tools.deepvirfinder_models` | models/ of the protocol clone | `databases.dvf_models` | your path | same | |

## CheckV and the vOTU catalog

| mp75 key | mp75 value | ViroStack module/parameter | value in recipe | status | note |
|---|---|---|---|---|---|
| `parameters.checkv.enabled` | true | `viral_quality.enabled` | true | same | |
| `parameters.checkv.exclude_contaminated` | false | `viral_quality.community_max_contamination` | 100 | same | no contamination filter |
| `parameters.assembly.min_contig_length_bp` | 1000 | `viral_quality.community_min_length` | 1000 | same | mp75 passes this key to the CheckV filter as `--min-length` (04_catalog.smk) |
| `rule microplastic_checkv_filter_candidates (no viral-gene filter)` | none | `viral_quality.min_viral_genes` | 0 | same | 0 makes the evidence test always true |
| `rule microplastic_checkv_filter_candidates (sequences)` | the callers' untrimmed candidates | `viral_quality` community tier | CheckV's `viruses.fna` and `proviruses.fna` | different | ViroStack clusters CheckV's sequences: a provirus enters as its viral region, and the 1000 bp floor applies after trimming. mp75 clustered the untrimmed candidate. Only CheckV-detected proviruses differ |
| `experiment.catalog_scope` | one_catalog_per_experiment | `viral_catalog` | one catalog per samples table | same | |
| `parameters.votu.ani_percent` | 95 | `viral_catalog.ani_percent` | 95 | same | aniclust `--min_ani` |
| `parameters.votu.shorter_sequence_coverage_percent` | 85 | `viral_catalog.shorter_sequence_coverage_percent` | 85 | same | `--min_tcov 85 --min_qcov 0` in both |
| `parameters.votu.blast_query_shards` | 16 | `viral_catalog.query_shards` | 16 | same | operational |
| `rule microplastic_catalog_blast_shard` | megablast, all targets, `6 std qlen slen` | `viral_catalog` | the same command | same | |
| `paths.tools.anicalc` | CheckV anicalc.py (mp75 copy) | `viral_catalog.anicalc_script` | null (bundled) | same | byte-identical, SHA-256 compared 2026-11-18 |
| `paths.tools.aniclust` | CheckV aniclust.py (mp75 copy) | `viral_catalog.aniclust_script` | null (bundled) | same | byte-identical |
| `rule microplastic_collect_candidates (identifiers)` | SAMPLE__ID__SHA16 | `viral_catalog` | the same scheme | same | ID is the community sequence's id, so a trimmed provirus carries CheckV's `_1` suffix |
| `rule microplastic_catalog_checkv` | CheckV on the representatives | `catalog_quality.enabled` | true | same | |
| `rule microplastic_prodigal` | `prodigal -p meta` on the representatives | shared `predict_viral_genes` | `prodigal -p meta` | same | |

## Abundance and diversity

| mp75 key | mp75 value | ViroStack module/parameter | value in recipe | status | note |
|---|---|---|---|---|---|
| `parameters.mapping.method` | bwa | `viral_abundance.protocol` | bwa_samtools_breadth_filtered | same | `bwa mem`, samtools sort, idxstats, coverage |
| `parameters.mapping.min_reference_coverage_percent` | 90 | `viral_abundance.breadth_filtered.min_reference_coverage_percent` | 90 | same | the aggregator is a port of mp75's |
| `parameters.mapping.emit_counts` | true | `viral_abundance` | always written | same | `votu_counts_breadth_filtered.tsv` |
| `parameters.mapping.emit_tpm` | true | `viral_abundance` | always written | same | `votu_tpm.tsv` |
| `parameters.mapping.emit_rpkm` | true | `viral_abundance` | always written | same | `votu_rpkm.tsv` |
| `parameters.mapping.emit_mean_depth` | true | `viral_abundance` | always written | same | `votu_mean_depth.tsv` |
| `workflow.default_abundance_unit` | unresolved | none | none | not available | ViroStack has no project-wide unit; each consumer names its matrix (diversity and AMG evidence read TPM, the summary all four) |
| `rule microplastic_report_tables (votu_tpm.tsv)` | breadth-filtered TPM | `viral_diversity.policy` | breadth_filtered | same | Shannon (natural log), Gini-Simpson and Bray-Curtis; mp75's Bray-Curtis on TPM equals the relative-abundance form because every sample's TPM sums to one million |

## Annotation and hosts

| mp75 key | mp75 value | ViroStack module/parameter | value in recipe | status | note |
|---|---|---|---|---|---|
| `parameters.annotation.genomad` | true | `viral_annotation.tools.genomad` | true | same | `genomad end-to-end` without extra options in both |
| `parameters.annotation.phabox2` | true | `viral_annotation.tools.phabox` | true | same | `--task end_to_end --skip Y` in both |
| `rule microplastic_phabox2 --len` | 1500 | `viral_annotation.phabox_min_length_bp` | 1500 | same | |
| `parameters.annotation.imgvr` | true | `viral_annotation.tools.imgvr` | true | same | |
| `rule microplastic_imgvr -db` | IMGVR_all_nucleotides | `viral_annotation.imgvr_index_prefix` | IMGVR_all_nucleotides | same | |
| `rule microplastic_imgvr -max_target_seqs` | 10 | `viral_annotation.imgvr_max_targets` | 10 | same | same output columns |
| `rule microplastic_imgvr -evalue` | 1e-5 | `viral_annotation.imgvr_evalue` | 1e-5 | same | |
| `parameters.annotation.dramv` | true | `viral_annotation.tools.dramv` | true | same | |
| `rule microplastic_dramv_vs2_context` | VirSorter2 context run for DRAM-v | `viral_annotation.dramv_context` | true | same | `--prep-for-dramv --keep-original-seq` in both |
| `rule microplastic_dramv_vs2_context --min-length` | 1500 | `viral_annotation.context_min_length_bp` | 1500 | same | mp75 reused `virsorter2_min_length_bp` |
| `rule microplastic_dramv_* --min_contig_size` | 1000 | `viral_annotation.dramv_min_length_bp` | 1000 | same | ordinary and context runs |
| `rule microplastic_dramv (auxiliary flags)` | DRAM-v's own flags | shared `dramv_flag_correction` | flags A and T re-derived | different | ViroStack corrects DRAM-v 1.4.6's A and T flags before any use (CHANGELOG); high-confidence AMG sets can shrink. No setting turns it off |
| `parameters.annotation.eggnog` | true | `viral_annotation.tools.eggnog` | true | same | `emapper.py --itype proteins -m diamond` in both |
| `parameters.annotation.iphop` | true | `host_prediction.enabled` | true | same | |
| `parameters.annotation.iphop` | true | `host_prediction.mode` | default | same | the default iPHoP database |
| `parameters.annotation.iphop_shards` | 1 | `host_prediction` | one job | same | |
| `parameters.annotation.iphop_batch_validation_status` | not_required_single_shard | `host_prediction` | one job | same | a label for the one-shard case |
| `rule microplastic_iphop_shard` | FASTA check, `iphop predict --no_qc --add_tsv_output` | `host_prediction` | the same | same | |
| `rule microplastic_iphop_tool_evidence_shard` | WiSH and RaFAH evidence | `host_prediction.tool_evidence` | true | same | |
| `parameters.annotation.crispr` | false | `crispr.enabled` | false | same | `crispr_host_prediction` is not in the configuration either |

## Gene sharing, AMG evidence and summary tables

| mp75 key | mp75 value | ViroStack module/parameter | value in recipe | status | note |
|---|---|---|---|---|---|
| `scientific_analysis.gene_sharing.executable` | vcontact2 | `gene_sharing` | vConTACT3 3.2.4 | different | ViroStack has only vConTACT3; mp75 itself switched to it in Stage 3 v22 (next row) |
| `rule microplastic_gene_sharing (Stage 3 v22: vConTACT3, DB v232)` | vConTACT3 3.2.4, RefSeq v232, prokaryotes | `gene_sharing.enabled`, `gene_sharing.reference_parquet` | true, v232/RefSeq.232.g2g.parquet | same | `databases.vcontact3` version 232 |
| `rule microplastic_amg_evidence --max-contamination` | 5.0 | `amg_evidence.max_contamination` | 5.0 | same | the script's default; the rule does not override it |
| `rule microplastic_master_tables (IMG/VR identity)` | 95 | `result_summary.extensions.imgvr_identity_percent` | 95.0 | same | consensus taxonomy from IMG/VR |
| `rule microplastic_master_tables (IMG/VR coverage)` | 0.85 | `result_summary.extensions.imgvr_query_coverage_percent` | 85.0 | same | fraction in mp75, percent here |
| `rule microplastic_master_tables (IMG/VR lineage table)` | IMGVR_all_Sequence_information-high_confidence.tsv | `result_summary.imports.imgvr_metadata` | null (comment says how) | same | set it to that table of your IMG/VR release; without it the IMG/VR step of the consensus is skipped |
| `rule microplastic_master_tables (IMG/VR best hit)` | coverage of the single best HSP | `result_summary` | merged span of all HSPs of the best subject | different | method change of 2026-11 (CHANGELOG): more vOTUs pass 95 % / 85 % |
| `rule microplastic_master_tables (iPHoP host)` | last row kept (lowest-scoring candidate) | `result_summary` | highest-confidence candidate | different | method change (CHANGELOG) |
| `rule microplastic_p0_branches (host consensus)` | host strings compared as written; PhaBOX `-` counted | `result_summary.extensions.host_evidence` | genus level, no-prediction ignored, Candidatus dropped, above-genus hosts not counted | different | method changes (CHANGELOG) |
| `rule microplastic_p0_branches (lifestyle)` | PhaBOX `-` reported as a lifestyle named `-` | `result_summary` lifestyle tables | Unresolved | different | method change (CHANGELOG) |
| `functional_panel.evalue` | 1e-5 | `functional_annotation.evalue` | 1e-5 | same | module off in the recipe, see `functional_databases` |
| `functional_panel.min_id` | 30 | `functional_annotation.min_identity` | 30.0 | same | |
| `functional_panel.query_cover` | 50 | `functional_annotation.query_coverage` | 50.0 | same | |
| `functional_panel.subject_cover` | 50 | `functional_annotation.subject_coverage` | 50.0 | same | |
| `functional_databases` | 16 enabled protein databases (resfinder disabled) | `functional_annotation.diamond_databases` | off; the ids are in the comment | same | register each database under its id and list the ids; off so that a new project does not need 16 databases to pass `check` |
| `functional_profiles` | VOGDB HMMs | `functional_annotation.hmm_profiles` | off; vogdb in the comment | same | |
| `rule microplastic_kegg_modules` | KEGG pathway, module and BRITE sums from the master table | `functional_summary.kegg` | off; comment says how | same | needs a `kegg_mapping` database |

## MAGs

| mp75 key | mp75 value | ViroStack module/parameter | value in recipe | status | note |
|---|---|---|---|---|---|
| `mag.enable` | false (release gate) | none | MAG modules on | not available | mp75's gate stayed closed until its MAG tools were checked; the MAG line then ran in Stage 3. ViroStack has no gate: a module runs when enabled |
| `mag.priority` | P0 | none | none | not available | a planning label |
| `rule mag_reference (exact union)` | all assemblies, SHA-256 union | `mag_binning.method` | exact_union | same | |
| `rule mag_reference / mag_dastool (identifiers)` | MP75_c..., MP75_MAG_... | `mag_binning.id_prefix` | MP75 | same | gives mp75's identifiers; change it for a new study if you like |
| `mag.min_contig_bp` | 2500 | `mag_binning.min_contig_bp` | 2500 | same | reference filter, MetaBAT2 `-m`, MaxBin2 `-min_contig_length` |
| `rule mag_dastool -l` | metabat2,concoct,maxbin2 | `mag_binning.binners` | metabat2, concoct, maxbin2 | same | DAS Tool with DIAMOND; CONCOCT on 10 kb pieces with its default clusters and iterations |
| `rule mag_refinem` | RefineM audit, always run | `mag_binning.refinem_audit` | false | different | Kept off until the owner decides. It was off because `refinem_audit: true` failed `check` (RUN001, risk R18); fixed 2026-11-18, the audit tables are now delivered to `results/mag_binning/refinem/`. RefineM removes nothing in either workflow, so MAG selection is the same; only the audit tables are missing |
| `mag.completeness` | 50 | `mag_quality.completeness` | 50 | same | CheckM2 and GUNC in both |
| `mag.contamination` | 10 | `mag_quality.contamination` | 10 | same | |
| `mag.hq_completeness` | 90 | `mag_quality.hq_completeness` | 90 | same | |
| `mag.hq_contamination` | 5 | `mag_quality.hq_contamination` | 5 | same | |
| `mag.primary_ani` | 0.90 | `mag_catalog.primary_ani` | 0.90 | same | dRep with fastANI |
| `mag.secondary_ani` | 0.95 | `mag_catalog.secondary_ani` | 0.95 | same | |
| `mag.aligned_fraction` | 0.30 | `mag_catalog.aligned_fraction` | 0.30 | same | |
| `mag.completeness / mag.contamination (dRep -comp/-con)` | 50 / 10 | `mag_catalog.dereplication` | null (mag_quality's thresholds) | same | ViroStack also passes dRep's default `-l 50000` |
| `rule mag_taxonomy` | GTDB-Tk `classify_wf` | `mag_catalog.taxonomy` | true | same | |
| `mag.gtdb_release` | r232 | `mag_catalog.gtdb_release` | r232 | same | |
| `rule mag_taxonomy (--skip_ani_screen)` | passed by the checkout's run_mag.py; dropped in Stage 3 v22 | `mag_catalog` | not passed | same | matches the Stage 3 release v22 (GTDB-Tk 2.7.2 with the ANI screen); differs from the run_mag.py of the mp75 checkout |
| `rule mag_abundance --methods` | relative_abundance mean covered_fraction | `mag_abundance.methods` | relative_abundance, mean, covered_fraction | same | CoverM genome `--coupled` |
| `rule mag_eggnog` | eggNOG-mapper on the high-quality marker subset | `mag_annotation.tools.eggnog` | true | same | Prodigal `-p single` on the same subset |
| `rule mag_kofam` | KofamScan | `mag_annotation.tools.kofam` | true | same | |
| `mag.function_panels` | dbcan_cazy, pcycdb, ncycdb_95, scycdb | `mag_annotation.databases` | empty; the ids are in the comment | same | register each database under its id and list the ids |
| `mag.kofam_profiles` | DRAM's KOfam profile directory | `databases.kofam_profiles` | your path | same | |
| `mag.kofam_ko_list` | empty (not validated) | `databases.kofam_ko_list` | your path | same | |
| `mag.gtdb_database` | GTDB-Tk data r232 | `databases.gtdb` | your path | same | |
| `mag.checkm2_database` | empty (an exact DIAMOND file) | `databases.checkm2` | your path | same | |
| `mag.gunc_database` | empty (an exact DIAMOND file) | `databases.gunc` | your path | same | |
| `mag.host_tree_database` | empty | `host_prediction.build_trees` | false | same | no custom MAG host database in the overlay. Stage 3 later built one; here: `mode: both` with `build_trees` and its compatibility evidence |
| `mag.host_tree_release` | empty | `host_prediction.gtdb_release` | null | same | |
| `mag.host_tree_compatibility_verified` | false | `host_prediction.compatibility_evidence` | null | same | |
| `mag.bacteria_outgroup` | empty | `host_prediction.bacteria_outgroup` | null | same | |
| `mag.archaea_outgroup` | empty | `host_prediction.archaea_outgroup` | null | same | |
| `rule microplastic_virus_mag_join` | vOTU-MAG join (14_integration.smk) | `mag_virus_integration` | off; comment says how | same | needs `host_prediction` mode `both` and a sample metadata table |

## Tool versions

ViroStack pins every tool in `workflow/envs/*.yaml`; the recipe cannot change them.

| mp75 key | mp75 value | ViroStack module/parameter | value in recipe | status | note |
|---|---|---|---|---|---|
| `versions.snakemake` | 9.23.1 | `workflow/envs/controller.yaml` | 9.27.1 | different | the scheduler; it runs no analysis itself |
| `versions.python` | 3.14.6 | `workflow/envs/controller.yaml` | 3.11 | different | the controller's Python; every tool has its own environment |
| `versions.fastp` | 1.3.4 | `workflow/envs/fastp.yaml` | 1.3.4 | same | |
| `versions.megahit` | 1.2.9 | `workflow/envs/megahit.yaml` | 1.2.9 | same | |
| `versions.virsorter2` | 2.2.4 | `workflow/envs/virsorter2.yaml` | 2.2.4 | same | |
| `versions.checkv` | 1.1.1 | `workflow/envs/checkv.yaml` | 1.1.1 | same | |
| `versions.bwa` | 0.7.19 | `workflow/envs/bwa.yaml`, `abundance.yaml` | 0.7.19 | same | |
| `versions.samtools` | 1.23.1 | `workflow/envs/abundance.yaml`, `bwa.yaml` | 1.23.1 | same | the MAG mapping environment has 1.24 (sorting and indexing only) |
| `versions.iphop` | 1.4.2 | `workflow/envs/iphop.yaml` | 1.4.2 | same | |
| `versions.phabox2` | 2.1.13 | `workflow/envs/phabox.yaml` | 2.1.13 | same | |
| `versions.vibrant` | 1.0.1 | `workflow/envs/vibrant.yaml` | 1.2.1 | different | ViroStack runs VIBRANT 1.2.1 only (its output validator is version-specific), as mp75's `vibrant_shared` overlay did; the frozen file's own VIBRANT was 1.0.1 |
| `versions.prodigal` | 2.6.3 | `workflow/envs/prodigal.yaml` | 2.6.3 | same | |
| `versions.seqkit` | 2.13.0 | `viral_catalog` | not used | same | mp75 used it to extract representatives and for assembly statistics; ViroStack extracts the representatives in its catalog script |
| `versions.blast` | 2.17.0 | `workflow/envs/catalog.yaml` | 2.17.0 | same | |

The frozen file records no version for geNomAD, DRAM, eggNOG-mapper, the MAG tools or vConTACT3.
ViroStack pins geNomAD 1.12.0, DRAM 1.4.6, eggNOG-mapper 2.1.9, CheckM2 1.1.0, GUNC 1.1.1,
GTDB-Tk 2.7.2 (as Stage 3 v22), dRep 3.7.1, CoverM 0.8.0, DAS Tool 1.1.7, KofamScan 1.3.0 and
vConTACT3 3.2.4 (as Stage 3 v22). Compare them with the mp75 environments before claiming equality.

## Databases

The recipe's `databases.yaml` asks for these; register the release mp75 used.

| mp75 key | mp75 value | ViroStack module/parameter | value in recipe | status | note |
|---|---|---|---|---|---|
| `paths.databases.checkv` | checkv-db-v1.5 | `databases.checkv` | your path (registry builds v1.5) | same | |
| `paths.databases.virsorter2` | VirSorter2 database | `databases.virsorter2` | your path | same | |
| `paths.databases.genomad` | genomad_db (release not recorded) | `databases.genomad` | your path (registry builds v1.9) | same | check the version.txt of mp75's database and register that release |
| `paths.databases.phabox2` | phabox_db_v2_2 | `databases.phabox` | your path | same | |
| `paths.databases.imgvr` | IMG_VR_2022-12-19_7.1_high_confidence | `databases.imgvr` | your path (7.1) | same | |
| `paths.databases.dramv` | DRAM databases | `databases.dramv` | your path | same | |
| `paths.databases.iphop` | Jun_2025_pub_rw | `databases.iphop` | your path (Jun_2025) | same | |
| `paths.databases.eggnog` | eggNOG-mapper data | `databases.eggnog` | your path | same | |

## Workflow switches

| mp75 key | mp75 value | ViroStack module/parameter | value in recipe | status | note |
|---|---|---|---|---|---|
| `workflow.enable_stage0` ... `workflow.enable_stage4` | true | named stops (`config/stages.yaml`, `--stage`) | none | not available | mp75's stage permissions and gate files; ViroStack checks before the run (`check`, `plan`) and stops at a named stage, with no file every rule waits for (decision D4) |

## Scheduling and bookkeeping keys (not method settings)

| mp75 key | Where it goes in ViroStack |
|---|---|
| `parameters.qc.fastp_threads`, `resources.*` (threads, memory, runtime per step) | a profile (`set-threads`, `set-resources`); results do not depend on them. mp75 gave MEGAHIT all of its `mem_mb`, ViroStack 80 % |
| `environments.*` | `workflow/envs/*.yaml`, built by `pipeline.py prepare` |
| `paths.tools.*` other than the rows above (merge, CheckV input, catalog, abundance, table, report scripts) | ViroStack's own scripts, ported from these |
| `project.*`, `output.*`, `provenance.*`, `config_role`, `project_id`, `workflow_revision` | `project.root`, `run.directory`; the frozen release and identity of each run |
| `samples`, `intake.*` | `samples.tsv`; `pipeline.py intake` checks read files before a run |
| `experiment.*` other than `catalog_scope` (design labels) | no design is read: ViroStack's tables are design-free |
| `analysis_inputs.*`, `functional_databases[].path/state/evidence` | your `databases.yaml` and module parameters |

## mp75 steps with no ViroStack equivalent

- Gate files that every Stage 1 rule depends on (`stage1_gate.pass` ...). ViroStack validates with
  `check` and `plan` and stops at named stages instead (decision D4 of the hand-over goal).
- Experimental design and statistics: treatment effects and effect sizes (`microplastic_p0_branches`),
  PERMANOVA and contrasts, environment models (RDA, Mantel, VPA, SEM), networks and mechanism models
  (12_downstream_science.smk, 14_integration.smk). These are outside the general workflow
  ([migration coverage](../development/migration-coverage.md)).
- Research figures (07_analysis.smk and the publication, beta and AMG-context plots); ViroStack has
  the report preview only.
- Not compared here: the opt-in panels of 15_optional_panels.smk and 17_additional_panels.smk, and the
  separate numeric workflow (16_numeric_functional.smk, which includes MGE evidence); ViroStack has
  related modules (`defense`, `microdiversity`, `euk_rrna`, `functional_summary.mge`).
- mp75's public-catalog search and marker trees had empty inputs in the frozen science overlay; their
  ViroStack counterparts `reference_comparison` and `marker_tree` are off.

## ViroStack steps mp75 lacked

On in this recipe; none changes a value of the tables mp75 also made:

- `contamination_flags`: likely-bacterial and plasmid-like flags (a rule from the source study's thesis
  analysis, not the mp75 workflow). Flags only; `amg_evidence.demote_likely_bacterial` stays false.
- `sample_summary` (per-sample counts) and `report` (offline preview).
- Extra outputs of enabled modules: CheckV's genome-quality tier (`viral_quality`), accumulation,
  Chao2 and core vOTUs (`viral_diversity`), per-module `status.json`, provenance and a frozen release
  per run.

Not in this recipe: `microdiversity`, `microbial_profiles`, `euk_rrna`, `defense`, `reference_annotation`,
`reference_comparison`, `marker_tree`, `mag_collection`, `crispr_host_prediction`, and the optional CoverM
policies of `viral_abundance`.
