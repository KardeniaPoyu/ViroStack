# Empty-output survey

Which outputs of the built-in rules can be 0 bytes when the run is correct, so that an empty-output check
(`ensure(..., non_empty=True)`, which makes Snakemake fail a job whose output is empty) can be added only
where it cannot reject a correct result. Owner decision (2026-11-17): add a check only after a row is
confirmed; **no check was added with this survey**.

How the rows were classified (generated 2026-11-17 from the rules by a pattern over each output's path and its rule's command, not by running anything; 298 outputs: 56 no, 152 likely no, 23 yes, 46 unknown, 21 not applicable). The pattern is coarse: a row's verdict is a starting point to confirm, not a decision:

### Real-run census (2026-12-02)

One real 75-sample run of the built-in modules (read-only, `results/` to depth 4, 1,371 files) had only these
0-byte files: Snakemake's `.snakemake_timestamp` markers, a tool's stderr (`crispr_host_prediction/native`),
and one tool-native table, `functional_annotation/diamond/megares_v3.tsv` (DIAMOND without hits). Every
status record and every table written by a ViroStack script was non-empty. This agrees with the verdicts:
tool-native tables (`unknown`) can legitimately be empty and must not take the check; the `no` and `likely
no` rows were never empty in this run. It does not confirm a row by itself: the rule for adding a check
(a row confirmed in the script, or from a run with and without hits) still stands, and no check was added.

| Verdict | Meaning | Next step |
|---|---|---|
| no | A JSON record (`status.json`, manifests, provenance) written by a ViroStack script with `write_status` or `json.dumps`; never 0 bytes | Can take the check once a real run has written it (confirms the path is reached) |
| likely no | A table written by a ViroStack script, which writes a header even with no rows | Confirm in the script that the header is always written, then the check can go on |
| yes | A sequence file (FASTA/FASTQ, possibly gzipped): no sequence passing is a correct result, for example a sample without viral contigs or a filter that removes every read | No check (a gzipped empty file has a few header bytes, so it would pass anyway, but a plain FASTA would be 0 bytes) |
| unknown | A file a tool writes itself (BAM, tool reports, native tables); whether the tool writes 0 bytes when it finds nothing depends on the tool (BLAST tabular output, for example, is 0 bytes without hits) | Decide from the tool's documentation and from a real-run output with and without hits; needs the cluster outputs (not read in this survey) |
| n/a | Logs, benchmarks and `directory()` outputs | None |

Shared rules (in `workflow/rules/`) are listed as `(shared, FILE)`. Rules with several tools in one job (for example `viral_caller`, `viral_annotation_tool`) list each output
once; the verdict holds for every tool that writes it. A header-only table is not empty.

| Module | Rule | Output | Declared as | Can be 0 bytes with correct data? | Basis |
|---|---|---|---|---|---|
| qc | `qc_reads` | r1 | `r1=CTX.result("qc", "{sample}", "reads_1.fq.gz")` | yes | sequence file: no sequence passing is a correct result |
| qc | `qc_reads` | r2 | `r2=CTX.result("qc", "{sample}", "reads_2.fq.gz")` | yes | sequence file: no sequence passing is a correct result |
| qc | `qc_reads` | json | `json=CTX.result("qc", "{sample}", "fastp.json")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| qc | `qc_reads` | html | `html=CTX.result("qc", "{sample}", "fastp.html")` | unknown | tool-native output: decide from the tool's behaviour and a real-run output |
| qc | `qc_reads` | status | `status=CTX.result("qc", "{sample}", "status.json")` | no | JSON record written by a ViroStack script (write_status / json.dumps) |
| host_filter | `host_filter_reads` | r1 | `r1=CTX.result("host_filter", "{sample}", "reads_1.fq.gz")` | yes | sequence file: no sequence passing is a correct result |
| host_filter | `host_filter_reads` | r2 | `r2=CTX.result("host_filter", "{sample}", "reads_2.fq.gz")` | yes | sequence file: no sequence passing is a correct result |
| host_filter | `host_filter_reads` | status | `status=CTX.result("host_filter", "{sample}", "status.json")` | no | JSON record written by a ViroStack script (write_status / json.dumps) |
| assembly | `assemble_reads` | contigs | `contigs=CTX.result("assembly", "{sample}", "contigs.fna")` | yes | sequence file: no sequence passing is a correct result |
| assembly | `assemble_reads` | status | `status=CTX.result("assembly", "{sample}", "status.json")` | no | JSON record written by a ViroStack script (write_status / json.dumps) |
| viral_detection | `prepare_dvf_script` | script | `script=_dvf_script` | unknown | tool-native output: decide from the tool's behaviour and a real-run output |
| viral_detection | `viral_caller` | candidates | `candidates=CTX.work("viral_detection", "{sample}", "{tool}", "candidates.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| viral_detection | `viral_caller` | status | `status=CTX.work("viral_detection", "{sample}", "{tool}", "status.json")` | no | JSON record written by a ViroStack script (write_status / json.dumps) |
| viral_detection | `merge_viral_candidates` | fasta | `fasta=CTX.result("viral_detection", "{sample}", "candidates.fna")` | yes | sequence file: no sequence passing is a correct result |
| viral_detection | `merge_viral_candidates` | provenance | `provenance=CTX.result("viral_detection", "{sample}", "sources.tsv")` | no | JSON record written by a ViroStack script (write_status / json.dumps) |
| viral_detection | `merge_viral_candidates` | status | `status=CTX.result("viral_detection", "{sample}", "status.json")` | no | JSON record written by a ViroStack script (write_status / json.dumps) |
| viral_quality | `assess_viral_quality` | community | `community=CTX.result("viral_quality", "{sample}", "community.fna")` | yes | sequence file: no sequence passing is a correct result |
| viral_quality | `assess_viral_quality` | genome | `genome=CTX.result("viral_quality", "{sample}", "genome_quality.fna")` | yes | sequence file: no sequence passing is a correct result |
| viral_quality | `assess_viral_quality` | uncertain | `uncertain=CTX.result("viral_quality", "{sample}", "uncertain.fna")` | yes | sequence file: no sequence passing is a correct result |
| viral_quality | `assess_viral_quality` | quality | `quality=CTX.result("viral_quality", "{sample}", "quality_summary.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| viral_quality | `assess_viral_quality` | decisions | `decisions=CTX.result("viral_quality", "{sample}", "decisions.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| viral_quality | `assess_viral_quality` | viruses | `viruses=CTX.result("viral_quality", "{sample}", "viruses.fna")` | yes | sequence file: no sequence passing is a correct result |
| viral_quality | `assess_viral_quality` | proviruses | `proviruses=CTX.result("viral_quality", "{sample}", "proviruses.fna")` | yes | sequence file: no sequence passing is a correct result |
| viral_quality | `assess_viral_quality` | status | `status=CTX.result("viral_quality", "{sample}", "status.json")` | no | JSON record written by a ViroStack script (write_status / json.dumps) |
| viral_catalog | `collect_viral_catalog` | fasta | `fasta=_allseq` | unknown | tool-native output: decide from the tool's behaviour and a real-run output |
| viral_catalog | `collect_viral_catalog` | members | `members=CTX.result("viral_catalog", "members.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| viral_catalog | `split_viral_catalog` | shards | `shards=_queries` | unknown | tool-native output: decide from the tool's behaviour and a real-run output |
| viral_catalog | `split_viral_catalog` | manifest | `manifest=CTX.work("viral_catalog", "queries", "manifest.tsv")` | no | JSON record written by a ViroStack script (write_status / json.dumps) |
| viral_catalog | `catalog_blast_database` | - | `directory(_db_dir)` | n/a | directory output (ensure() does not apply) |
| viral_catalog | `catalog_blast_shard` | - | `CTX.work("viral_catalog", "blast", "query_{shard}.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| viral_catalog | `build_viral_catalog` | fasta | `fasta=CTX.result("viral_catalog", "representatives.fna")` | yes | sequence file: no sequence passing is a correct result |
| viral_catalog | `build_viral_catalog` | clusters | `clusters=CTX.result("viral_catalog", "clusters.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| viral_catalog | `build_viral_catalog` | membership | `membership=CTX.result("viral_catalog", "membership.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| viral_catalog | `build_viral_catalog` | status | `status=CTX.result("viral_catalog", "status.json")` | no | JSON record written by a ViroStack script (write_status / json.dumps) |
| viral_abundance | `viral_mapping_index` | - | `directory(CTX.work("viral_abundance", "index"))` | n/a | directory output (ensure() does not apply) |
| viral_abundance | `viral_read_mapping` | mapping | `mapping=directory(CTX.result("viral_abundance", "mapping", "{sample}"))` | n/a | directory output (ensure() does not apply) |
| viral_abundance | `summarize_viral_abundance` | matrices | `matrices=[ CTX.viral_abundance(_k, "breadth_filtered") for _k in ("counts", "tpm", "rpk...` | unknown | tool-native output: decide from the tool's behaviour and a real-run output |
| viral_abundance | `summarize_viral_abundance` | - | `+ [CTX.result("viral_abundance", "unfiltered", "votu_raw_mapped_reads.tsv")]` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| viral_abundance | `summarize_viral_abundance` | status | `status=CTX.viral_abundance("status", "breadth_filtered")` | unknown | tool-native output: decide from the tool's behaviour and a real-run output |
| viral_abundance | `viral_coverm_profiles` | - | `[ CTX.work("viral_abundance", "profiles", f"{{sample}}.{_p}.coverm.tsv") for _p in _abu...` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| viral_abundance | `summarize_viral_coverm` | matrices | `matrices=[ CTX.viral_coverm_pattern(_k) for _k in ("counts", "tpm", "rpkm", "mean_depth...` | unknown | tool-native output: decide from the tool's behaviour and a real-run output |
| viral_abundance | `summarize_viral_coverm` | status | `status=CTX.viral_coverm_pattern("status")` | unknown | tool-native output: decide from the tool's behaviour and a real-run output |
| viral_abundance | `viral_mapping_sensitivity` | - | `CTX.result("viral_abundance", "mapping_policy_sensitivity.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| viral_annotation | `annotation_viral_context` | fasta | `fasta=CTX.work("dramv_context", "context.fna")` | yes | sequence file: no sequence passing is a correct result |
| viral_annotation | `annotation_viral_context` | affi | `affi=CTX.work("dramv_context", "affi.tab")` | unknown | tool-native output: decide from the tool's behaviour and a real-run output |
| viral_annotation | `annotation_viral_context` | status | `status=CTX.work("dramv_context", "status.json")` | no | JSON record written by a ViroStack script (write_status / json.dumps) |
| viral_annotation | `viral_annotation_tool` | native | `native=CTX.result("viral_annotation", "{tool}", "native.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| viral_annotation | `viral_annotation_tool` | evidence | `evidence=CTX.result("viral_annotation", "{tool}", "evidence.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| viral_annotation | `viral_annotation_tool` | status | `status=CTX.result("viral_annotation", "{tool}", "status.json")` | no | JSON record written by a ViroStack script (write_status / json.dumps) |
| viral_annotation | `viral_annotation_genomad` | native | `native=CTX.result("viral_annotation", "genomad", "native.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| viral_annotation | `viral_annotation_genomad` | taxonomy | `taxonomy=CTX.result("viral_annotation", "genomad", "taxonomy.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| viral_annotation | `viral_annotation_genomad` | classification | `classification=CTX.result("viral_annotation", "genomad", "classification.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| viral_annotation | `viral_annotation_genomad` | evidence | `evidence=CTX.result("viral_annotation", "genomad", "evidence.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| viral_annotation | `viral_annotation_genomad` | status | `status=CTX.result("viral_annotation", "genomad", "status.json")` | no | JSON record written by a ViroStack script (write_status / json.dumps) |
| viral_annotation | `summarize_viral_annotation` | manifest | `manifest=CTX.result("viral_annotation", "manifest.tsv")` | no | JSON record written by a ViroStack script (write_status / json.dumps) |
| viral_annotation | `summarize_viral_annotation` | evidence | `evidence=CTX.result("viral_annotation", "evidence.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| viral_annotation | `summarize_viral_annotation` | status | `status=CTX.result("viral_annotation", "status.json")` | no | JSON record written by a ViroStack script (write_status / json.dumps) |
| mag_binning | `mag_reference` | fasta | `fasta=CTX.work("mag", "reference", "contigs.fa")` | yes | sequence file: no sequence passing is a correct result |
| mag_binning | `mag_reference` | cut | `cut=CTX.work("mag", "reference", "cut.fa")` | yes | sequence file: no sequence passing is a correct result |
| mag_binning | `mag_reference` | bed | `bed=CTX.work("mag", "reference", "cut.bed")` | unknown | tool-native output: decide from the tool's behaviour and a real-run output |
| mag_binning | `mag_reference` | sources | `sources=CTX.work("mag", "reference", "contig_sources.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| mag_binning | `mag_reference` | indices | `indices=multiext( CTX.work("mag", "reference", "contigs.fa"), ".amb", ".ann", ".bwt", "...` | yes | sequence file: no sequence passing is a correct result |
| mag_binning | `mag_mapping` | bam | `bam=CTX.work("mag", "mapping", "{sample}", "reads.bam")` | unknown | tool-native BAM/index (has a header when written; confirm with a real-run output) |
| mag_binning | `mag_mapping` | bai | `bai=CTX.work("mag", "mapping", "{sample}", "reads.bam.bai")` | unknown | tool-native BAM/index (has a header when written; confirm with a real-run output) |
| mag_binning | `mag_coverage` | metabat | `metabat=CTX.work("mag", "coverage", "metabat.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| mag_binning | `mag_coverage` | concoct | `concoct=CTX.work("mag", "coverage", "concoct.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| mag_binning | `mag_coverage` | maxbin | `maxbin=CTX.work("mag", "coverage", "maxbin_abund_list.txt")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| mag_binning | `mag_coverage` | matrix | `matrix=CTX.work("mag", "coverage", "contig_coverage_matrix.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| mag_binning | `mag_coverage` | abund | `abund=expand(CTX.work("mag", "coverage", "{sample}.abund"), sample=MAG_COVERAGE)` | unknown | tool-native output: decide from the tool's behaviour and a real-run output |
| mag_binning | `mag_binner` | - | `CTX.work("mag", "binning", "{binner}", "contigs2bin.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| mag_binning | `mag_ensemble` | genomes | `genomes=directory(CTX.work("mag", "dastool", "bins"))` | n/a | directory output (ensure() does not apply) |
| mag_binning | `mag_ensemble` | mapping | `mapping=CTX.work("mag", "dastool", "contig_to_bin.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| mag_binning | `mag_refinem` | stats | `stats=CTX.work("mag", "refinem", "stats", "scaffold_stats.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| mag_binning | `mag_refinem` | outliers | `outliers=CTX.work("mag", "refinem", "outliers", "outliers.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| mag_binning | `mag_binning_delivery` | genomes | `genomes=directory(CTX.result("mag_binning", "genomes"))` | n/a | directory output (ensure() does not apply) |
| mag_binning | `mag_binning_delivery` | mapping | `mapping=CTX.result("mag_binning", "contig_to_bin.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| mag_quality | `mag_import_candidates` | - | `directory(MAG_CANDIDATES)` | n/a | directory output (ensure() does not apply) |
| mag_quality | `mag_checkm2` | - | `CTX.work("mag", "checkm2", "quality_report.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| mag_quality | `mag_gunc` | - | `CTX.work("mag", "gunc", "gunc.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| mag_quality | `mag_select` | genomes | `genomes=directory(CTX.work("mag", "select", "bins"))` | n/a | directory output (ensure() does not apply) |
| mag_quality | `mag_select` | quality | `quality=CTX.work("mag", "select", "mag_quality.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| mag_quality | `mag_select` | info | `info=CTX.work("mag", "select", "genomeInfo.csv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| mag_quality | `mag_select` | status | `status=CTX.work("mag", "select", "status.json")` | no | JSON record written by a ViroStack script (write_status / json.dumps) |
| mag_quality | `mag_quality_delivery` | quality | `quality=MAG_QUALITY` | unknown | tool-native output: decide from the tool's behaviour and a real-run output |
| mag_quality | `mag_quality_delivery` | status | `status=CTX.result("mag_quality", "status.json")` | no | JSON record written by a ViroStack script (write_status / json.dumps) |
| mag_quality | `mag_quality_delivery` | genomes | `genomes=directory(CTX.result("mag_quality", "genomes"))` | n/a | directory output (ensure() does not apply) |
| mag_collection | `mag_collect_existing` | genomes | `genomes=directory(CTX.result("mag_collection", "genomes"))` | n/a | directory output (ensure() does not apply) |
| mag_collection | `mag_collect_existing` | quality | `quality=CTX.result("mag_collection", "quality.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| mag_collection | `mag_collect_existing` | mapping | `mapping=CTX.result("mag_collection", "source_mapping.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| mag_collection | `mag_collect_existing` | provenance | `provenance=CTX.result("mag_collection", "provenance.json")` | no | JSON record written by a ViroStack script (write_status / json.dumps) |
| mag_collection | `mag_collect_candidates` | genomes | `genomes=directory(CTX.result("mag_collection", "genomes"))` | n/a | directory output (ensure() does not apply) |
| mag_collection | `mag_collect_candidates` | contigs | `contigs=CTX.result("mag_collection", "candidate_contig_to_bin.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| mag_collection | `mag_collect_candidates` | mapping | `mapping=CTX.result("mag_collection", "source_mapping.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| mag_collection | `mag_collect_candidates` | provenance | `provenance=CTX.result("mag_collection", "provenance.json")` | no | JSON record written by a ViroStack script (write_status / json.dumps) |
| mag_catalog | `mag_import_selected` | - | `directory(MAG_SELECTED)` | n/a | directory output (ensure() does not apply) |
| mag_catalog | `mag_genome_info` | - | `CTX.work("mag", "genomeInfo.csv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| mag_catalog | `mag_dereplicate` | genomes | `genomes=directory(CTX.work("mag", "drep", "dereplicated_genomes"))` | n/a | directory output (ensure() does not apply) |
| mag_catalog | `mag_dereplicate` | mapping | `mapping=CTX.work("mag", "drep", "candidate_to_representative.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| mag_catalog | `mag_dereplicate` | status | `status=CTX.work("mag", "drep", "status.json")` | no | JSON record written by a ViroStack script (write_status / json.dumps) |
| mag_catalog | `mag_catalog_delivery` | genomes | `genomes=directory(MAG_REPRESENTATIVES)` | n/a | directory output (ensure() does not apply) |
| mag_catalog | `mag_catalog_delivery` | mapping | `mapping=CTX.result("mag_catalog", "candidate_to_representative.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| mag_catalog | `mag_candidate_promotion` | mapping | `mapping=CTX.result("mag_catalog", "candidate_to_representative_all.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| mag_catalog | `mag_candidate_promotion` | contigs | `contigs=CTX.result("mag_catalog", "candidate_contig_to_bin.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| mag_catalog | `mag_candidate_promotion` | candidate_quality | `candidate_quality=CTX.result("mag_catalog", "candidate_quality.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| mag_catalog | `mag_candidate_promotion` | representative_quality | `representative_quality=CTX.result("mag_catalog", "mag_quality.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| mag_catalog | `mag_candidate_promotion` | representative_contigs | `representative_contigs=CTX.result("mag_catalog", "contig_to_bin.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| mag_catalog | `mag_candidate_promotion` | provenance | `provenance=CTX.result("mag_catalog", "candidate_promotion.provenance.json")` | no | JSON record written by a ViroStack script (write_status / json.dumps) |
| mag_catalog | `mag_taxonomy` | - | `CTX.result("mag_catalog", "taxonomy", "mag_taxonomy.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| mag_abundance | `mag_abundance_sample` | - | `CTX.result("mag_abundance", "{sample}", "abundance.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| mag_abundance | `mag_abundance_long` | table | `table=CTX.result("mag_abundance", "mag_abundance.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| mag_abundance | `mag_abundance_long` | provenance | `provenance=CTX.result("mag_abundance", "mag_abundance.provenance.json")` | no | JSON record written by a ViroStack script (write_status / json.dumps) |
| mag_annotation | `mag_genes` | proteins | `proteins=CTX.work("mag", "orfs", "proteins.faa")` | yes | sequence file: no sequence passing is a correct result |
| mag_annotation | `mag_genes` | mapping | `mapping=CTX.work("mag", "orfs", "protein_to_mag.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| mag_annotation | `mag_genes` | status | `status=CTX.work("mag", "orfs", "orf_status.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| mag_annotation | `mag_gene_delivery` | proteins | `proteins=CTX.result("mag_annotation", "proteins.faa")` | yes | sequence file: no sequence passing is a correct result |
| mag_annotation | `mag_gene_delivery` | mapping | `mapping=CTX.result("mag_annotation", "protein_to_mag.tsv")` | unknown | tool-native output: decide from the tool's behaviour and a real-run output |
| mag_annotation | `mag_gene_delivery` | status | `status=CTX.result("mag_annotation", "orf_status.tsv")` | unknown | tool-native output: decide from the tool's behaviour and a real-run output |
| mag_annotation | `mag_eggnog` | - | `CTX.result("mag_annotation", "eggnog", "mag.emapper.annotations")` | unknown | tool-native output: decide from the tool's behaviour and a real-run output |
| mag_annotation | `mag_kofam` | - | `CTX.result("mag_annotation", "kofam", "kofam.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| mag_annotation | `mag_functional_panel` | - | `CTX.result("mag_annotation", "panels", "{panel}", "hits.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| mag_annotation | `mag_function_long` | table | `table=CTX.result("mag_annotation", "mag_function.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| mag_annotation | `mag_function_long` | provenance | `provenance=CTX.result("mag_annotation", "mag_function.provenance.json")` | no | JSON record written by a ViroStack script (write_status / json.dumps) |
| host_prediction | `host_build_trees` | trees | `trees=directory(HOST_TREES)` | n/a | directory output (ensure() does not apply) |
| host_prediction | `host_build_trees` | manifest | `manifest=HOST_TREE_MANIFEST` | no | JSON record written by a ViroStack script (write_status / json.dumps) |
| host_prediction | `host_custom_database` | record | `record=HOST_CUSTOM_RECORD` | unknown | tool-native output: decide from the tool's behaviour and a real-run output |
| host_prediction | `host_custom_database` | database | `database=directory(CTX.result("host_prediction", "custom", "database"))` | n/a | directory output (ensure() does not apply) |
| host_prediction | `host_prediction` | record | `record=CTX.result("host_prediction", "prediction", "predictions.json")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| host_prediction | `host_prediction` | native | `native=directory(CTX.result("host_prediction", "prediction", "native"))` | n/a | directory output (ensure() does not apply) |
| host_prediction | `host_prediction_custom` | record | `record=CTX.result("host_prediction", "custom_prediction", "predictions.json")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| host_prediction | `host_prediction_custom` | native | `native=directory(CTX.result("host_prediction", "custom_prediction", "native"))` | n/a | directory output (ensure() does not apply) |
| host_prediction | `host_tool_evidence` | table | `table=CTX.result("host_prediction", "{prediction}", "iphop_tool_evidence.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| host_prediction | `host_tool_evidence` | provenance | `provenance=CTX.result( "host_prediction", "{prediction}", "iphop_tool_evidence_provenan...` | no | JSON record written by a ViroStack script (write_status / json.dumps) |
| host_prediction | `host_evidence_long` | table | `table=CTX.result("host_prediction", "virus_host_evidence.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| host_prediction | `host_evidence_long` | provenance | `provenance=CTX.result("host_prediction", "virus_host_evidence.provenance.json")` | no | JSON record written by a ViroStack script (write_status / json.dumps) |
| gene_sharing | `gene_sharing_references` | - | `VC_IDS` | unknown | tool-native output: decide from the tool's behaviour and a real-run output |
| gene_sharing | `gene_sharing_run` | native | `native=directory(VC_NATIVE)` | n/a | directory output (ensure() does not apply) |
| gene_sharing | `gene_sharing_run` | accepted | `accepted=f"{VC_ACCEPTED}/vcontact3_accepted.json"` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| gene_sharing | `gene_sharing_run` | receipt | `receipt=VC_RECEIPT` | unknown | tool-native output: decide from the tool's behaviour and a real-run output |
| gene_sharing | `gene_sharing_summary` | files | `files=expand( CTX.result("gene_sharing", "summary", "{name}"), name=[ "query_assignment...` | no | JSON record written by a ViroStack script (write_status / json.dumps) |
| functional_annotation | `functional_diamond` | hits | `hits=CTX.result("functional_annotation", "diamond", "{database}.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| functional_annotation | `functional_diamond` | status | `status=CTX.result("functional_annotation", "diamond", "{database}.status.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| functional_annotation | `functional_diamond_summary` | detail | `detail=CTX.result("functional_annotation", "summary", "functional_hits_detail.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| functional_annotation | `functional_diamond_summary` | summary | `summary=CTX.result("functional_annotation", "summary", "functional_database_summary.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| functional_annotation | `functional_diamond_summary` | manifest | `manifest=CTX.result("functional_annotation", "summary", "functional_panel_manifest.tsv")` | no | JSON record written by a ViroStack script (write_status / json.dumps) |
| functional_annotation | `functional_diamond_summary` | index | `index=CTX.result("functional_annotation", "summary", "functional_panel_index.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| functional_annotation | `functional_hmm` | hits | `hits=CTX.result("functional_annotation", "hmm", "{database}.tbl")` | unknown | tool-native output: decide from the tool's behaviour and a real-run output |
| functional_annotation | `functional_hmm` | status | `status=CTX.result("functional_annotation", "hmm", "{database}.status.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| functional_annotation | `functional_hmm_summary` | - | `CTX.result("functional_annotation", "hmm", "summary", "{database}.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| functional_annotation | `functional_hmm_manifest` | - | `CTX.result("functional_annotation", "hmm", "profile_panel_manifest.tsv")` | no | JSON record written by a ViroStack script (write_status / json.dumps) |
| functional_annotation | `functional_amrfinder` | - | `CTX.result("functional_annotation", "amrfinderplus", "hits.tsv")` | unknown | tool-native output: decide from the tool's behaviour and a real-run output |
| functional_annotation | `functional_amrfinder_summary` | - | `CTX.result("functional_annotation", "amrfinderplus", "summary.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| functional_annotation | `functional_resfinder` | - | `CTX.result("functional_annotation", "resfinder", "hits.tsv")` | unknown | tool-native output: decide from the tool's behaviour and a real-run output |
| functional_annotation | `functional_delivery` | - | `CTX.result("functional_annotation", "files.json")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| microbial_profiles | `microbial_kraken2` | report | `report=CTX.result("microbial_profiles", "kraken2", "{sample}.report.tsv")` | unknown | tool-native output: decide from the tool's behaviour and a real-run output |
| microbial_profiles | `microbial_kraken2` | classified | `classified=CTX.result("microbial_profiles", "kraken2", "{sample}.classified.tsv")` | unknown | tool-native output: decide from the tool's behaviour and a real-run output |
| microbial_profiles | `microbial_kraken2_summary` | merged | `merged=CTX.result("microbial_profiles", "kraken2", "kraken2_report_merged.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| microbial_profiles | `microbial_kraken2_summary` | taxonomy | `taxonomy=CTX.result("microbial_profiles", "kraken2", "kraken2_taxonomy_table.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| microbial_profiles | `microbial_metaphlan` | profile | `profile=CTX.result("microbial_profiles", "metaphlan", "{sample}.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| microbial_profiles | `microbial_metaphlan` | status | `status=CTX.result("microbial_profiles", "metaphlan", "{sample}.status.json")` | no | JSON record written by a ViroStack script (write_status / json.dumps) |
| microbial_profiles | `microbial_metaphlan_merge` | - | `CTX.result("microbial_profiles", "metaphlan", "summary", "merged_abundance_table.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| microbial_profiles | `microbial_humann` | genes | `genes=CTX.result("microbial_profiles", "humann", "{sample}", "{sample}_genefamilies.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| microbial_profiles | `microbial_humann` | abundance | `abundance=CTX.result("microbial_profiles", "humann", "{sample}", "{sample}_pathabundanc...` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| microbial_profiles | `microbial_humann` | coverage | `coverage=CTX.result("microbial_profiles", "humann", "{sample}", "{sample}_pathcoverage....` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| microbial_profiles | `microbial_humann` | status | `status=CTX.result("microbial_profiles", "humann", "{sample}", "status.json")` | no | JSON record written by a ViroStack script (write_status / json.dumps) |
| microbial_profiles | `microbial_humann_merge` | genes | `genes=CTX.result("microbial_profiles", "humann", "genefamilies_joined.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| microbial_profiles | `microbial_humann_merge` | abundance | `abundance=CTX.result("microbial_profiles", "humann", "pathabundance_joined.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| microbial_profiles | `microbial_humann_merge` | coverage | `coverage=CTX.result("microbial_profiles", "humann", "pathcoverage_joined.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| crispr | `crispr_arrays` | spacers | `spacers=CTX.result("crispr", "{sample}", "spacers.fna")` | yes | sequence file: no sequence passing is a correct result |
| crispr | `crispr_arrays` | gff | `gff=CTX.result("crispr", "{sample}", "arrays.gff")` | unknown | tool-native output: decide from the tool's behaviour and a real-run output |
| crispr | `crispr_arrays` | status | `status=CTX.result("crispr", "{sample}", "status.json")` | no | JSON record written by a ViroStack script (write_status / json.dumps) |
| crispr | `crispr_viral_matches` | hits | `hits=CTX.result("crispr", "shared", "hits.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| crispr | `crispr_viral_matches` | status | `status=CTX.result("crispr", "shared", "status.json")` | no | JSON record written by a ViroStack script (write_status / json.dumps) |
| defense | `defense_systems` | - | `CTX.result("defense", "tables.json")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| microdiversity | `microdiversity_index` | - | `directory(CTX.work("microdiversity", "index"))` | n/a | directory output (ensure() does not apply) |
| microdiversity | `microdiversity_mapping` | bam | `bam=CTX.result("microdiversity", "{sample}", "reads.bam")` | unknown | tool-native BAM/index (has a header when written; confirm with a real-run output) |
| microdiversity | `microdiversity_mapping` | bai | `bai=CTX.result("microdiversity", "{sample}", "reads.bam.bai")` | unknown | tool-native BAM/index (has a header when written; confirm with a real-run output) |
| microdiversity | `microdiversity_profile` | - | `CTX.result("microdiversity", "{sample}", "profile", "output", "profile_scaffold_info.tsv")` | unknown | tool-native output: decide from the tool's behaviour and a real-run output |
| microdiversity | `microdiversity_compare` | - | `CTX.result("microdiversity", "comparison", "output", "comparison_comparisonsTable.tsv")` | unknown | tool-native output: decide from the tool's behaviour and a real-run output |
| reference_annotation | `reference_phrog_metadata` | table | `table=CTX.result("reference_annotation", "phrog", "phrog_annotation_normalized.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| reference_annotation | `reference_phrog_metadata` | manifest | `manifest=CTX.result("reference_annotation", "phrog", "phrog_annotation_manifest.tsv")` | no | JSON record written by a ViroStack script (write_status / json.dumps) |
| reference_annotation | `reference_envhog` | hits | `hits=CTX.result("reference_annotation", "envhogdb", "top_hits.tsv")` | unknown | tool-native output: decide from the tool's behaviour and a real-run output |
| reference_annotation | `reference_envhog` | status | `status=CTX.result("reference_annotation", "envhogdb", "status.tsv")` | unknown | tool-native output: decide from the tool's behaviour and a real-run output |
| reference_annotation | `reference_refseq` | hits | `hits=CTX.result("reference_annotation", "refseq_viral", "hits.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| reference_annotation | `reference_refseq` | status | `status=CTX.result("reference_annotation", "refseq_viral", "status.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| reference_annotation | `reference_refseq_summary` | - | `CTX.result("reference_annotation", "refseq_viral", "summary.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| reference_annotation | `reference_ictv_join` | - | `CTX.result("reference_annotation", "ictv", "joined.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| reference_annotation | `reference_faprotax` | - | `CTX.result("reference_annotation", "faprotax", "guilds.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| euk_rrna | `euk_rrna_extract` | fasta | `fasta=CTX.result("euk_rrna", "{sample}.euk_rrna.fa")` | yes | sequence file: no sequence passing is a correct result |
| euk_rrna | `euk_rrna_extract` | gff | `gff=CTX.result("euk_rrna", "{sample}.euk_rrna.gff")` | unknown | tool-native output: decide from the tool's behaviour and a real-run output |
| euk_rrna | `euk_rrna_silva_query` | query | `query=CTX.result("euk_rrna", "euk18S_all.fa")` | yes | sequence file: no sequence passing is a correct result |
| euk_rrna | `euk_rrna_silva_database` | database | `database=directory(CTX.work("euk_rrna", "silva_db"))` | n/a | directory output (ensure() does not apply) |
| euk_rrna | `euk_rrna_silva_database` | taxonomy | `taxonomy=CTX.result("euk_rrna", "silva_tax.tsv.gz")` | unknown | tool-native output: decide from the tool's behaviour and a real-run output |
| euk_rrna | `euk_rrna_silva_split` | chunks | `chunks=EUK_QUERY_CHUNKS` | unknown | tool-native output: decide from the tool's behaviour and a real-run output |
| euk_rrna | `euk_rrna_silva_chunk` | hits | `hits=CTX.work("euk_rrna", "silva_chunks", "hits_{chunk}.tsv")` | unknown | tool-native output: decide from the tool's behaviour and a real-run output |
| euk_rrna | `euk_rrna_silva_merge` | hits | `hits=CTX.result("euk_rrna", "euk18S_vs_silva.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| euk_rrna | `euk_rrna_silva_lca` | lca | `lca=CTX.result("euk_rrna", "euk18S_lca.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| catalog_quality | `assess_catalog_quality` | quality | `quality=CTX.result("catalog_quality", "quality_summary.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| catalog_quality | `assess_catalog_quality` | complete | `complete=CTX.result("catalog_quality", "complete_genomes.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| catalog_quality | `assess_catalog_quality` | contamination | `contamination=CTX.result("catalog_quality", "contamination.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| catalog_quality | `assess_catalog_quality` | status | `status=CTX.result("catalog_quality", "status.json")` | no | JSON record written by a ViroStack script (write_status / json.dumps) |
| contamination_flags | `contamination_flags` | flags | `flags=CTX.result("contamination_flags", "votu_flags.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| contamination_flags | `contamination_flags` | status | `status=CTX.result("contamination_flags", "status.json")` | no | JSON record written by a ViroStack script (write_status / json.dumps) |
| result_summary | `build_result_summary` | annotation | `annotation=CTX.result("result_summary", "annotation.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| result_summary | `build_result_summary` | abundance | `abundance=CTX.result("result_summary", "abundance.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| result_summary | `build_result_summary` | states | `states=CTX.result("result_summary", "sources.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| result_summary | `build_result_summary` | status | `status=CTX.result("result_summary", "status.json")` | no | JSON record written by a ViroStack script (write_status / json.dumps) |
| result_summary | `build_result_summary` | lifestyle | `lifestyle=CTX.result("result_summary", "lifestyle_by_sample.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| result_summary | `build_result_summary` | lifestyle_summary | `lifestyle_summary=CTX.result("result_summary", "lifestyle_summary.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| result_summary | `build_result_summary` | host | `host=CTX.result("result_summary", "host_coupling.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| result_summary | `build_result_summary` | host_summary | `host_summary=CTX.result("result_summary", "host_coupling_aggregates.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| result_summary | `summary_taxonomy_composition` | table | `table=CTX.result("result_summary", "extensions", "taxonomy_composition_by_sample.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| result_summary | `summary_taxonomy_composition` | status | `status=CTX.result("result_summary", "extensions", "taxonomy_status.json")` | no | JSON record written by a ViroStack script (write_status / json.dumps) |
| result_summary | `summary_imgvr_comparison` | votu | `votu=CTX.result("result_summary", "extensions", "novelty_by_votu.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| result_summary | `summary_imgvr_comparison` | sample | `sample=CTX.result("result_summary", "extensions", "novelty_by_sample.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| result_summary | `summary_imgvr_comparison` | manifest | `manifest=CTX.result("result_summary", "extensions", "novelty_threshold_manifest.tsv")` | no | JSON record written by a ViroStack script (write_status / json.dumps) |
| result_summary | `summary_imgvr_comparison` | status | `status=CTX.result("result_summary", "extensions", "imgvr_status.json")` | no | JSON record written by a ViroStack script (write_status / json.dumps) |
| result_summary | `summary_lifestyle_evidence` | evidence | `evidence=CTX.result("result_summary", "extensions", "lifestyle_tool_evidence.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| result_summary | `summary_lifestyle_evidence` | consensus | `consensus=CTX.result("result_summary", "extensions", "lifestyle_consensus.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| result_summary | `summary_lifestyle_evidence` | status | `status=CTX.result("result_summary", "extensions", "lifestyle_status.json")` | no | JSON record written by a ViroStack script (write_status / json.dumps) |
| result_summary | `summary_host_evidence` | evidence | `evidence=CTX.result("result_summary", "extensions", "host_evidence.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| result_summary | `summary_host_evidence` | consensus | `consensus=CTX.result("result_summary", "extensions", "host_consensus.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| result_summary | `summary_host_evidence` | sankey | `sankey=CTX.result("result_summary", "extensions", "host_sankey.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| result_summary | `summary_host_evidence` | status | `status=CTX.result("result_summary", "extensions", "host_status.json")` | no | JSON record written by a ViroStack script (write_status / json.dumps) |
| result_summary | `summary_amg_context` | context | `context=CTX.result("result_summary", "extensions", "amg_context.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| result_summary | `summary_amg_context` | carrier | `carrier=CTX.result("result_summary", "extensions", "amg_carrier_abundance.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| result_summary | `summary_amg_context` | status | `status=CTX.result("result_summary", "extensions", "amg-context_status.json")` | no | JSON record written by a ViroStack script (write_status / json.dumps) |
| result_summary | `summary_amg_tiers` | tiers | `tiers=CTX.result("result_summary", "extensions", "amg_tier_summary.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| result_summary | `summary_amg_tiers` | ko | `ko=CTX.result("result_summary", "extensions", "amg_ko_summary.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| result_summary | `summary_amg_tiers` | status | `status=CTX.result("result_summary", "extensions", "amg-summary_status.json")` | no | JSON record written by a ViroStack script (write_status / json.dumps) |
| result_summary | `summary_amg_host` | table | `table=CTX.result("result_summary", "extensions", "amg_host_summary.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| result_summary | `summary_amg_host` | status | `status=CTX.result("result_summary", "extensions", "amg-host_status.json")` | no | JSON record written by a ViroStack script (write_status / json.dumps) |
| amg_evidence | `evidence_amg` | genes | `genes=CTX.result("amg_evidence", "genes.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| amg_evidence | `evidence_amg` | votu | `votu=CTX.result("amg_evidence", "votu_summary.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| amg_evidence | `evidence_amg` | qc | `qc=CTX.result("amg_evidence", "qc_summary.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| functional_summary | `evidence_mge` | genes | `genes=CTX.result("functional_summary", "mge", "mge_gene_evidence.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| functional_summary | `evidence_mge` | votu | `votu=CTX.result("functional_summary", "mge", "mge_votu_summary.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| functional_summary | `evidence_mge` | carrier | `carrier=CTX.result("functional_summary", "mge", "mge_carrier_abundance.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| functional_summary | `evidence_mge` | manifest | `manifest=CTX.result("functional_summary", "mge", "mge_evidence_manifest.tsv")` | no | JSON record written by a ViroStack script (write_status / json.dumps) |
| functional_summary | `evidence_kegg_abundance_adapter` | abundance | `abundance=KEGG_ABUNDANCE` | unknown | tool-native output: decide from the tool's behaviour and a real-run output |
| functional_summary | `evidence_kegg_abundance_adapter` | metadata | `metadata=KEGG_METADATA` | unknown | tool-native output: decide from the tool's behaviour and a real-run output |
| functional_summary | `evidence_kegg` | detail | `detail=CTX.result("functional_summary", "kegg", "kegg_ko_pathway_module_brite_detail.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| functional_summary | `evidence_kegg` | pathway_tpm | `pathway_tpm=CTX.result("functional_summary", "kegg", "kegg_pathway_tpm.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| functional_summary | `evidence_kegg` | pathway_reads | `pathway_reads=CTX.result("functional_summary", "kegg", "kegg_pathway_mapped_reads.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| functional_summary | `evidence_kegg` | module_tpm | `module_tpm=CTX.result("functional_summary", "kegg", "kegg_module_tpm.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| functional_summary | `evidence_kegg` | module_reads | `module_reads=CTX.result("functional_summary", "kegg", "kegg_module_mapped_reads.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| functional_summary | `evidence_kegg` | brite_tpm | `brite_tpm=CTX.result("functional_summary", "kegg", "kegg_brite_tpm.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| functional_summary | `evidence_kegg` | brite_reads | `brite_reads=CTX.result("functional_summary", "kegg", "kegg_brite_mapped_reads.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| functional_summary | `evidence_kegg` | manifest | `manifest=CTX.result("functional_summary", "kegg", "kegg_aggregation_manifest.json")` | no | JSON record written by a ViroStack script (write_status / json.dumps) |
| mag_virus_integration | `mag_virus_matrix` | matrix | `matrix=CTX.result("mag_virus_integration", "mag_matrix.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| mag_virus_integration | `mag_virus_matrix` | unmapped | `unmapped=CTX.result("mag_virus_integration", "unmapped.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| mag_virus_integration | `mag_virus_matrix` | provenance | `provenance=CTX.result("mag_virus_integration", "matrix.provenance.json")` | no | JSON record written by a ViroStack script (write_status / json.dumps) |
| mag_virus_integration | `mag_virus_join` | joined | `joined=CTX.result("mag_virus_integration", "virus_mag_by_sample.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| mag_virus_integration | `mag_virus_join` | unmatched | `unmatched=CTX.result("mag_virus_integration", "host_predictions_not_MAG_specific.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| mag_virus_integration | `mag_virus_join` | function | `function=CTX.result("mag_virus_integration", "mag_function_evidence.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| mag_virus_integration | `mag_virus_join` | manifest | `manifest=CTX.result("mag_virus_integration", "deliverables.tsv")` | no | JSON record written by a ViroStack script (write_status / json.dumps) |
| mag_virus_integration | `mag_virus_join` | provenance | `provenance=CTX.result("mag_virus_integration", "join.provenance.json")` | no | JSON record written by a ViroStack script (write_status / json.dumps) |
| reference_comparison | `public_reference_search` | receipt | `receipt=CTX.work("reference_comparison", "search", "{catalog}", "catalog.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| reference_comparison | `public_reference_search` | hsps | `hsps=CTX.work("reference_comparison", "search", "{catalog}", "all_hsps.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| reference_comparison | `public_reference_search` | provenance | `provenance=CTX.work("reference_comparison", "search", "{catalog}", "provenance.json")` | no | JSON record written by a ViroStack script (write_status / json.dumps) |
| reference_comparison | `public_reference_manifest` | - | `CTX.work("reference_comparison", "catalogs.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| reference_comparison | `public_reference_comparison` | audit | `audit=CTX.result("reference_comparison", "public_catalog_pair_audit.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| reference_comparison | `public_reference_comparison` | overlap | `overlap=CTX.result("reference_comparison", "public_catalog_overlap.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| reference_comparison | `public_reference_comparison` | votu | `votu=CTX.result("reference_comparison", "novelty_by_votu.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| reference_comparison | `public_reference_comparison` | provenance | `provenance=CTX.result("reference_comparison", "provenance.json")` | no | JSON record written by a ViroStack script (write_status / json.dumps) |
| marker_tree | `infer_marker_tree` | - | `directory(CTX.result("marker_tree", "{family}"))` | n/a | directory output (ensure() does not apply) |
| sample_summary | `sample_summary_tables` | tables | `tables=_summary_outputs` | unknown | tool-native output: decide from the tool's behaviour and a real-run output |
| sample_summary | `sample_summary_tables` | status | `status=_summary_status` | unknown | tool-native output: decide from the tool's behaviour and a real-run output |
| viral_diversity | `viral_diversity` | alpha | `alpha=CTX.result("viral_diversity", "alpha.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| viral_diversity | `viral_diversity` | bray_curtis | `bray_curtis=CTX.result("viral_diversity", "bray_curtis.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| viral_diversity | `viral_diversity` | scores | `scores=CTX.result("viral_diversity", "pcoa_scores.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| viral_diversity | `viral_diversity` | eigenvalues | `eigenvalues=CTX.result("viral_diversity", "pcoa_eigenvalues.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| viral_diversity | `viral_diversity` | accumulation | `accumulation=CTX.result("viral_diversity", "accumulation.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| viral_diversity | `viral_diversity` | richness | `richness=CTX.result("viral_diversity", "richness_estimates.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| viral_diversity | `viral_diversity` | beta_sorensen | `beta_sorensen=CTX.result("viral_diversity", "beta_sorensen.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| viral_diversity | `viral_diversity` | beta_turnover | `beta_turnover=CTX.result("viral_diversity", "beta_turnover.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| viral_diversity | `viral_diversity` | beta_nestedness | `beta_nestedness=CTX.result("viral_diversity", "beta_nestedness.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| viral_diversity | `viral_diversity` | beta_multisite | `beta_multisite=CTX.result("viral_diversity", "beta_multisite.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| viral_diversity | `viral_diversity` | prevalence | `prevalence=CTX.result("viral_diversity", "prevalence.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| viral_diversity | `viral_diversity` | core | `core=CTX.result("viral_diversity", "core_votus.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| viral_diversity | `viral_diversity` | core_summary | `core_summary=CTX.result("viral_diversity", "core_summary.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| viral_diversity | `viral_diversity` | status | `status=CTX.result("viral_diversity", "status.json")` | no | JSON record written by a ViroStack script (write_status / json.dumps) |
| crispr_host_prediction | `crispr_host_run` | stdout | `stdout=CTX.result("crispr_host_prediction", "native", "stdout.txt")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| crispr_host_prediction | `crispr_host_run` | stderr | `stderr=CTX.result("crispr_host_prediction", "native", "stderr.txt")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| crispr_host_prediction | `crispr_host_run` | provenance | `provenance=CTX.result("crispr_host_prediction", "native", "inputs.json")` | no | JSON record written by a ViroStack script (write_status / json.dumps) |
| crispr_host_prediction | `crispr_host_evidence` | evidence | `evidence=CTX.result("crispr_host_prediction", "host_evidence.tsv")` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| crispr_host_prediction | `crispr_host_evidence` | status | `status=CTX.result("crispr_host_prediction", "status.json")` | no | JSON record written by a ViroStack script (write_status / json.dumps) |
| report | `report` | html | `html=str(CTX.run / "report/index.html")` | unknown | tool-native output: decide from the tool's behaviour and a real-run output |
| (shared, workflow/rules/annotation.smk) | `dramv_flag_correction` | annotations | `annotations=DRAMV_ANNOTATIONS` | unknown | tool-native output: decide from the tool's behaviour and a real-run output |
| (shared, workflow/rules/annotation.smk) | `dramv_flag_correction` | delta | `delta=f"{DRAMV_AUDIT}/flag_delta.tsv"` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| (shared, workflow/rules/annotation.smk) | `dramv_flag_correction` | gained | `gained=f"{DRAMV_AUDIT}/gained_genes.tsv"` | likely no | table from a ViroStack script, which writes a header (confirm in the script) |
| (shared, workflow/rules/annotation.smk) | `dramv_flag_correction` | status | `status=f"{DRAMV_AUDIT}/status.json"` | no | JSON record written by a ViroStack script (write_status / json.dumps) |
| (shared, workflow/rules/databases.smk) | `prepare_database` | - | `str(OPERATION_ROOT / "{resource}" / "{version}" / "operation.json")` | unknown | tool-native output: decide from the tool's behaviour and a real-run output |
| (shared, workflow/rules/genes.smk) | `predict_viral_genes` | proteins | `proteins=CTX.work("genes", "proteins.faa")` | yes | sequence file: no sequence passing is a correct result |
| (shared, workflow/rules/genes.smk) | `predict_viral_genes` | genes | `genes=CTX.work("genes", "genes.fna")` | yes | sequence file: no sequence passing is a correct result |
| (shared, workflow/rules/genes.smk) | `predict_viral_genes` | gff | `gff=CTX.work("genes", "genes.gff")` | unknown | tool-native output: decide from the tool's behaviour and a real-run output |
| (shared, workflow/rules/genes.smk) | `predict_viral_genes` | stat | `stat=CTX.work("genes", "genes.stat")` | unknown | tool-native output: decide from the tool's behaviour and a real-run output |
| (shared, workflow/rules/genes.smk) | `predict_viral_genes` | status | `status=CTX.work("genes", "status.json")` | no | JSON record written by a ViroStack script (write_status / json.dumps) |
| (shared, workflow/rules/mag.smk) | `mag_effective_configuration` | config | `config=MAG_CONFIG` | unknown | tool-native output: decide from the tool's behaviour and a real-run output |
