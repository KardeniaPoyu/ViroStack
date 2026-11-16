# Chunking survey of the built-in modules

Which heavy steps could be split into chunks that run as separate jobs on many nodes (the chunking kit:
`workflow/scripts/lib/chunks.py`, [chunking](../../skills/virome-maintain/references/chunking.md)). Written
2026-11-17 by reading the rules and from how each tool is documented to behave; **nothing here is tested
and no module was changed**. A step marked "yes" may be chunked only after a test shows that split and
unsplit outputs are equal (`lib.chunks.equal_when_split`), and, for a module above `<=L2`, a real-data
comparison on the cluster. The chunk count defaults to 1, which keeps today's rules.

Kinds: **per sample** steps already run as one job per sample, so samples spread over nodes without
chunking; **catalog** steps run once over all samples and are the ones chunking helps most.

| Module | Rule | Tool | Kind | Split? | Why (to confirm in the test) |
|---|---|---|---|---|---|
| qc | `qc_reads` | fastp | per sample | no need | One job per sample already; reads of one sample are filtered independently, but one sample is rarely the bottleneck |
| host_filter | `host_filter_reads` | BWA-MEM, SAMtools | per sample | no need | One job per sample already |
| assembly | `assemble_reads` | MEGAHIT | per sample | no | An assembly needs all reads of the sample together |
| viral_detection | `viral_caller` | VirSorter2, VIBRANT, DeepVirFinder | per sample | yes, by contig (check each tool) | Calls are made per contig; check that no tool normalises scores over the input and that output order is kept |
| viral_quality | `assess_viral_quality` | CheckV | per sample | yes, by contig (check) | Completeness and contamination are estimated per sequence; check every output file (quality summary, viruses/proviruses FASTA) merges in order |
| viral_catalog | `catalog_blast_shard` | BLAST | catalog | already chunked | `query_shards` (16); merged in query order before clustering |
| viral_catalog | `build_viral_catalog` | ANI clustering | catalog | no | Clustering compares every pair; a split changes clusters |
| catalog_quality | `assess_catalog_quality` | CheckV | catalog | yes, by representative (check) | Per-sequence estimates, as for viral_quality; catalog-wide, so the most useful CheckV split |
| (shared) | `predict_viral_genes` | Prodigal(-gv), meta mode | catalog | yes, by contig (check) | Meta mode uses pre-trained models per sequence; check gene numbering per contig is independent of the input |
| viral_annotation | `viral_annotation_genomad` | geNomad | catalog | check, likely no by default | geNomad's score calibration uses the composition of the whole input; splitting changes calibrated scores unless calibration is off |
| viral_annotation | `viral_annotation_tool` (DRAM-v) | DRAM-v | catalog | check | Gene annotations are per gene; the AMG distillation and the VirSorter2 input are per contig; check `annotations.tsv` and distill outputs merge exactly |
| viral_annotation | `viral_annotation_tool` (PhaBOX) | PhaBOX | catalog | no (check) | PhaGCN builds a graph that includes the input contigs, so one contig's label can depend on others |
| viral_annotation | `viral_annotation_tool` (eggNOG) | eggNOG-mapper | catalog | yes, by protein (check) | Per-protein search against a fixed database |
| viral_abundance | `viral_read_mapping` | BWA-MEM, SAMtools | per sample | no need | One job per sample already; the index is shared |
| host_prediction | `host_prediction` | iPHoP | catalog | yes, by virus (check) | Predictions are made per input virus; iPHoP's own documentation suggests batching large inputs; check outputs merge exactly |
| host_prediction | `host_build_trees` | GTDB-Tk de novo | catalog | no | Tree building uses all genomes together |
| gene_sharing | `gene_sharing_run` | vConTACT3 | catalog | no | Gene-sharing network over all genomes |
| mag_binning | binning rules | binners, DAS Tool, RefineM | per assembly | no | Binning uses all contigs and coverages together |
| mag_quality | `mag_checkm2`, `mag_gunc` | CheckM2, GUNC | catalog | yes, by genome (check) | Per-genome estimates |
| mag_catalog | `mag_dereplicate` | dRep | catalog | no | Dereplication compares every pair of genomes |
| mag_catalog | `mag_taxonomy` | GTDB-Tk classify | catalog | check | Placement is per genome, GTDB-Tk batches internally; check that results do not depend on batch composition |
| mag_annotation | `mag_genes`, `mag_eggnog`, `mag_kofam`, `mag_functional_panel` | Prodigal, eggNOG-mapper, KofamScan, DIAMOND | catalog | yes, by genome or protein (check) | Per-genome gene calls; per-protein searches against fixed databases (E-values depend on the database, not on other queries) |
| functional_annotation | `functional_diamond`, `functional_resfinder`, `functional_amrfinder` | DIAMOND, BLAST, AMRFinderPlus | catalog | yes, by protein (check) | Per-query searches against fixed databases |
| functional_annotation | `functional_hmm` | HMMER | catalog | check (depends on mode) | `hmmscan` (proteins as queries) is per query; `hmmsearch` (proteins as targets) computes E-values from the number of targets, so splitting changes them unless `-Z` is fixed |
| microbial_profiles | Kraken2, MetaPhlAn, HUMAnN | per sample | no need | One job per sample; profiles need the whole sample |
| crispr | `crispr_arrays`, `crispr_viral_matches` | MinCED, BLAST | catalog | yes, by contig (check) | Arrays are found per contig; spacer searches are per query |
| defense | `defense_systems` | DefenseFinder | catalog | yes, by whole replicon (check) | Systems are found from gene neighbourhoods inside one replicon; split only between replicons |
| microdiversity | inStrain rules | per sample | no | Profiles need all reads of the sample |
| reference_annotation | `reference_refseq`, `reference_envhog` | DIAMOND, MMseqs2 | catalog | yes, by query (check) | Per-query searches against fixed databases; check MMseqs2 E-values use the database size only |
| euk_rrna | `euk_rrna_silva_chunk` | BLAST | catalog | already chunked | `silva_chunks` (32); merged in query order before the LCA |
| reference_comparison | `public_reference_search` | BLAST | catalog | yes, by query (check) | Per-query search against a fixed reference |
| marker_tree | `infer_marker_tree` | alignment and IQ-TREE | catalog | no | A tree uses all sequences together |
| crispr_host_prediction | `crispr_host_run` | CrisprOpenDB | catalog | check | Matches are per virus; check the tool does not rank across inputs |
| summaries and reports | `result_summary`, `amg_evidence`, `sample_summary`, `viral_diversity`, `report` and others | ViroStack scripts | catalog | no need | Light tables; diversity statistics need all samples |

Most useful first, if the cluster time is the bottleneck: `catalog_quality` (CheckV on the catalog),
`viral_annotation` eggNOG and DRAM-v, `host_prediction` (iPHoP), `mag_annotation`, `functional_annotation`
DIAMOND. Each needs its own test, and for verified modules a real-data comparison, before it is enabled.
