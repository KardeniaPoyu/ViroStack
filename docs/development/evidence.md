# Evidence by module

One row per module: the highest [verification level](validation.md#verification-levels) that the repository's own records state, what that record covers, and what it does not. It only restates [implementation status](implementation-status.md) and [validation](validation.md); it adds no new evidence. Update it, not prose elsewhere, when a module is promoted. Files implementing each module: [module map](module-map.md).

Levels (from validation): L1 configuration/schema and interface checks; L2 DAG construction and disabled-module checks; L3 clean environment construction and actual program invocation; L4 resource compatibility and real-tool small-input tests; L5 representative complete local and Slurm paths; L6 scientific result comparison and independent checks.

`<=L2` means no module-specific run is recorded in the docs: the module is covered only by the local synthetic suite in `tests/`, and its tool environment, where it has one, is at most among the solve-only environments. No module has reached L5 or L6. Every L3/L4 row below is synthetic or toy input and is not biological validation.

| Module | Highest recorded | What the record covers | Not established |
|---|---|---|---|
| `qc` | L4 (synthetic) | fastp on synthetic paired reads, Linux: local executor inside a Slurm allocation and cluster-generic with a Slurm child job; 8 reads retained, 5 product identities recorded, sealed jobscript matched scheduler copy | Representative reads, so L5 is not claimed; other modules |
| `host_filter` | <=L2 | Local tests only | BWA host-filtering run, representative data |
| `assembly` | <=L2 | Local tests only | MEGAHIT run, representative data |
| `viral_detection` | <=L2 | Local tests only; VIBRANT environment is a candidate reconstruction; DeepVirFinder models stay external | Any caller run; candidate comparisons |
| `viral_quality` | L4 (real resource) | CheckV 1.1.1 with the v1.5 database (91 files, 6,834,680,055 bytes), mixed reference and synthetic input (2 candidates, 1 retained), empty input gives `no_candidates`, independent checker passed | Completeness accuracy, no-hit behavior, upstream checksum, other databases |
| `viral_catalog` | L4 (synthetic) | Real BLAST 2.17.0 and ANI helpers; three independent projects, two concurrent on one node, expected clusters, source and environment unchanged | Viral identity, reference-database concurrency, biological accuracy |
| `viral_abundance` | <=L2 for `breadth_filtered`; L4 (synthetic) earlier for the shared BWA/samtools mapping and CoverM policies | Breadth-filtered matrices equal a direct re-implementation and the migration-source aggregator byte for byte on a hand-computed fixture; the mapping step and CoverM policies had a fresh two-sample BWA/CoverM run before the default changed | Real-tool rerun of the new split rules, representative data, scientific accuracy |
| `viral_annotation` | <=L2 | Local tests only; DRAM-v flag correction covered by local tests | Any selected tool or database run; DRAM-v context |
| `mag_binning` | <=L2 | Local tests only | Binning tools, real data |
| `mag_quality` | <=L2 | Local tests only | CheckM2/GUNC runs |
| `mag_collection` | <=L2 | Local tests only | Real-tool run (the Linux integration test is for `mag_virus_integration`) |
| `mag_catalog` | <=L2 | Local tests only | Dereplication and taxonomy tool runs |
| `mag_abundance` | <=L2 | Local tests only | CoverM run on MAGs |
| `mag_annotation` | <=L2 | Local tests only | eggNOG/KOfam/DIAMOND runs |
| `host_prediction` | <=L2 | Local tests only | iPHoP, WiSH, RaFAH runs; predictions are not infection evidence |
| `gene_sharing` | L3 (installation only) | vConTACT3 3.2.4 installed in an isolated Linux environment; dependency check, CLI version/help, MMseqs2 and Networkit checks passed; installed code matched source | Reference database, any sample analysis or result |
| `functional_annotation` | L4 (resource preparation, toy) | Real DIAMOND 2.0.4 database build and search on a 69-amino-acid toy resource, schema 2 registration, read-only attachment, truncated and wrong-checksum rejection, same-version lock; the module's own rules are <=L2 | Official databases, biological annotation, the cleanup-after-publish ordering |
| `microbial_profiles` | <=L2 | Local tests only | Kraken2/MetaPhlAn/HUMAnN runs; Bracken is not implemented; not for enriched viromes |
| `crispr` | <=L2 | Local tests only | Tool runs, interpretable output contract |
| `defense` | <=L2 | Local tests only | Tool runs |
| `microdiversity` | <=L2 | Local tests only; inStrain environment (source-recorded 1.12.0, Python 3.14) is solve-only | inStrain run |
| `reference_annotation` | <=L2 | Local tests only | Resource and real-tool runs; PHROGs metadata is not a similarity search |
| `euk_rrna` | <=L2 | Local tests only | barrnap/SILVA runs |
| `catalog_quality` | <=L2 | Local tests only (the CheckV pilot above ran through `viral_quality`) | Run of this module's CheckV assessment |
| `result_summary` | <=L2 | Local tests only | Real producer outputs, scientific validation |
| `amg_evidence` | <=L2 | Local tests only | Real DRAM-v/CheckV inputs |
| `functional_summary` | <=L2 | Local tests only; KEGG wiring repaired, no prior successful run implied | Real-tool and input-contract validation |
| `mag_virus_integration` | L3 (Linux, opt-in, synthetic tables) | Two real Snakemake rules run in a prebuilt `core-python` Conda environment (needs `VIROME_TEST_CONDA_PREFIX`; skipped otherwise); passed on Linux | MAG science tools, biological results |
| `reference_comparison` | <=L2 | Local tests only | Reference identities and validation |
| `marker_tree` | <=L2 | Local tests only | Tree-tool runs |
| `sample_summary` | <=L2 | Local tests only | Run on real upstream outputs |
| `viral_diversity` | <=L2 | Local tests only | Run on a real abundance matrix |
| `crispr_host_prediction` | <=L2 | Local tests only | Run against a CrisprOpenDB checkout |
| `report` | <=L2 | Local tests only | Completeness or scientific acceptance |

Outside the module rows: 34 rule-referenced environment specifications have exact-SHA Conda dry-run (solve) evidence only; controller and fastp environments were created for the QC pilot; the local suite on revision `f3e9860` reported 353 passed, 3 skipped, 0 failed. Real Slurm execution beyond the QC pilot, concurrent shared-resource operation and interrupted-submission recovery remain untested.
