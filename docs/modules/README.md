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
| AMG evidence | DRAM-v annotations, representative CheckV quality and abundance | An annotation and its context do not demonstrate expression or metabolism |
| Functional summary | MGE gene evidence or KEGG aggregation, with explicit selected inputs | Carrier abundance is not gene expression; KEGG results depend on supplied mappings |
| Gene sharing | vConTACT3 3.2.4 against RefSeq 232 prokaryotes, with native outputs and derived summaries | Gene-sharing clusters are separate from taxonomy abundance and host infection |
| Functional annotation | Proteins against selected reference panels | Database evidence levels stay separate |
| Microbial profiles | Appropriate metagenomic reads to selected profiles | Enriched viromes are not complete community samples |
| Reference annotation | envHOGDB MMseqs search, RefSeq viral DIAMOND search, explicit ICTV table join, FAPROTAX taxonomy mapping | Independent opt-in tools; FAPROTAX requires metagenomic assay and a compatible supplied taxonomy table |
| CRISPR / defense / microdiversity | Explicit assembly, genome or read/reference inputs | Results need their own evidence and parameter interpretation |

All families are engineering candidates until their relevant environment, asset and real-tool gates have passed. See [validation](../development/validation.md). A historical tool execution elsewhere is not a verification receipt for this checkout.

Module-specific implementation details and method exceptions must be documented with the responsible module as they are verified. Do not infer full biological acceptance from the existence of a rule or configuration switch.

PHROGs is not implemented here: the corresponding source was a stub. Bracken is not supported by the current microbial-profile interface; do not infer Bracken results from Kraken2 output. Adding either requires an explicit method, resources and validation, not merely enabling a flag.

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
