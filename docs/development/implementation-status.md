# Implementation status and release constraints

This document tracks the public implementation, not historical project status. The substantial scientific implementation and defaults derive from a source baseline with targeted portability and defect patches. The detailed baseline/patch ledger is private pending review; copying code and passing synthetic tests do not establish scientific equivalence. An earlier internal migration candidate was delivered; further source migration is in progress before a consolidated review. It is not a production or public release.

| Capability | Current implementation | Readiness boundary |
|---|---|---|
| Project/configuration control | Explicit project roots, module selection, samples, checks, plans and isolated run/release paths | Configuration and structural tests are not a successful scientific run; check current command help and validation results. |
| QC, host filtering, assembly | fastp, BWA host filtering and MEGAHIT rules | Synthetic fastp QC passed on Linux; host filtering, assembly and representative-data validation remain. |
| Viral discovery, quality, catalog | VIBRANT, VirSorter2 and PyTorch DeepVirFinder selections; CheckV evidence-tier assessment; BLAST/CheckV clustering | Tool/database/script identities and candidate/quality/cluster outputs need independent comparisons. VIBRANT environment is a candidate reconstruction. |
| Viral abundance | BWA/CoverM primary and strict mapping policies, mapping-quality products and policy sensitivity | Validate reference identity, metric definitions and independent expected outputs. |
| Viral annotation | geNomad, PhaBOX, IMG/VR, eggNOG and DRAM-v adapters; optional separate DRAM-v context | Each selected tool and database requires its own real-tool validation; context is not established by ordinary annotation. |
| MAG construction, quality, catalog | Binning, CheckM2/GUNC, dereplication and optional taxonomy | Exact-union and samplewise modes have distinct meanings. Verify environments, genome identity, selection and real data. |
| MAG abundance and annotation | CoverM and selected eggNOG/KOfam/DIAMOND paths | External genome and quality evidence must be explicit; validate each enabled path. |
| Host prediction | iPHoP default and custom reference modes, including optional GTDB tree building | Custom references require compatible inputs and identities; recorded user-supplied compatibility evidence is not automatic confirmation of compatibility. Predictions do not establish infection. |
| Gene sharing | vConTACT3 3.2.4, RefSeq 232 prokaryotic CPU protocol; native outputs and derived summaries | Requires the specified reference and real-tool validation. Gene sharing is not abundance or proof of host infection. |
| Functional and reference annotation | Selected DIAMOND/HMM and resistance adapters; envHOGDB MMseqs, RefSeq viral, ICTV joins and FAPROTAX | Each reference adapter and data format needs its own resource and real-tool validation. FAPROTAX requires compatible taxonomy and a metagenomic assay. |
| Microbial profiles | Kraken2, MetaPhlAn, HUMAnN | Not supported for enriched virome community inference. Bracken is not implemented. |
| CRISPR, defense and microdiversity | Configurable detection, matching and diversity paths | Inputs and interpretable output contracts require selected-path tests and tool validation. |
| Catalog quality, result summary and AMG/MGE/KEGG evidence | Representative CheckV, source-specific summaries and functional evidence adapters | Migrated source helpers and targeted patches need real-tool, input contract and scientific validation. The KEGG missing-argument wiring was repaired; no prior successful run is implied. |
| Offline report | Navigation of selected available products | Does not establish completeness or scientific acceptance. |

PHROGs is unsupported because the source was a stub; implementing a method requires a separately reviewed design. Do not activate unavailable methods by inventing flags or placeholders. Exact versions, defaults and selected resources belong to the effective run configuration and release, not an assumed global version.

## Observed validation

A clean Linux controller candidate was created on the target HPC with pinned controller/executor package versions and a passing dependency check; an earlier failed bootstrap attempt remains recorded privately. A synthetic paired-read QC pilot first completed inside a Slurm allocation using Snakemake's local executor. A separate pilot then completed through the cluster-generic executor with a Slurm child job, using two CPUs, 4000 MB and a ten-minute limit. Both ran fastp through its Conda environment. In the cluster-generic pilot, all eight reads were retained (four records per mate), the run attempt succeeded, and five product identities were recorded. The submitted, sealed jobscript matched the scheduler-retained script by SHA256.

These observations apply to the specific frozen releases and synthetic QC inputs used in the pilots. An earlier local suite on the then-current revision reported 218 passed and two skipped; the skipped unit checks lacked the Snakemake utilities import in that test environment, while the generic submission path was exercised on the HPC. Local tests, environment setup, scheduler execution and scientific acceptance are distinct verification levels. Source-file hash checks found no changes to the two original source trees. The current migration continues after that evidence, with its consolidated review deferred until migration is complete; further code or profile changes need their own release and verification; these pilots do not validate other tools, reference databases or full scientific results.

## Constraints for a release

- User projects, data, diagnostics and run state stay outside the code checkout. Explicit existing inputs retain their identity and do not acquire fabricated upstream receipts.
- Snakemake owns the DAG and scheduling. Disabled modules must remain disabled through every entrypoint. Each running or queued job uses immutable release bytes; a code or method change starts a new release/run. Preserve active writers and original evidence during repair.
- Methods, tool/model/database identity, thresholds, IDs and output semantics need explicit compatibility decisions. An environment solve, DAG, prior run or test receipt is not a biological result.
- Synthetic fixtures and focused regression tests check specific behavior. Other clean Linux tool environments, real references, module-specific real-tool runs, representative workflows and scientific comparisons remain separate gates; see [validation](validation.md).
- The user chose to complete internal migration acceptance first and determine the public name, license and authorship later in connection with the paper. Internal verification can continue; public release remains unauthorized. Third-party code, models, assets and redistribution also need clearance before publication. Do not invent attribution or citation details.
