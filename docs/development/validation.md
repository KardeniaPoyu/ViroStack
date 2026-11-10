# Validation and release gates

This migration is a development candidate. Selected controller and synthetic QC paths were tested on earlier frozen releases as described in [implementation status](implementation-status.md). Those results do not validate the current worktree, complete reference construction or the full scientific workflow. Local synthetic tests establish only the behaviors they execute.

## Verification levels

1. Configuration/schema and interface checks.
2. DAG construction and disabled-module/external-input checks.
3. Clean environment construction and actual program invocation.
4. Resource content/index compatibility and real-tool small-input tests.
5. Representative complete local and Slurm paths.
6. Scientific result comparison and independent input/output checks.

Record each module's exact version, input, resource identity, execution environment, result and remaining limitations when promoting its support state. Do not use one whole-workflow PASS to hide untested optional modules.

## Pending consolidated review

The Linux external-table MAG integration test runs two real Snakemake rules. It requires `VIROME_TEST_CONDA_PREFIX` to point to a prebuilt, completed `core-python` Conda environment; the test checks Snakemake's own selected environment address and completion marker before execution. Without that explicit prefix it reports a skip with this reason. The structural GitHub Actions job installs the controller but does not prepare a Conda environment, so its skip is not an integration pass. This test uses synthetic tables and does not invoke MAG science tools or establish biological validation.

The scoped internal code and generic output migration is complete. The local suite on revision `f3e9860`, with source-parity checks, reported 353 passed, 3 skipped and 0 failed; two skips were due to missing `snakemake.utils` in the test interpreter and one was a Linux-only MAG integration DAG on macOS. A 207-file code/configuration/schema/test SHA256 snapshot was unchanged. The two profile tests and the MAG external-table integration test separately passed on Linux; this does not validate MAG binning, quality tools or biological results. Identify the exact source and configuration before deciding what remains to validate.

For the inspected candidate, 34 rule-referenced environment YAMLs retain exact-SHA Conda dry-run evidence only. Catalog, CheckV, abundance and DIAMOND resource preparation have the scoped real-tool checks described here; core-python was installed and used for the abundance fixture. Controller and fastp were separately created for the QC pilot, while unreferenced Bracken is excluded. The restored source inStrain 1.12.0/Python 3.14 specification remains among the solve-only environments. vConTACT3 3.2.4 has separately passed an isolated Linux installation, dependency check and CLI version/help checks, without a reference database or scientific run. Its installed `tqdm` Python distribution is 4.66.3; retained Conda metadata names a different transitive version and must not be treated as the installed file owner. These results apply only to the inspected specification bytes and do not validate changed specifications or scientific results.

A CheckV pilot exercised the pinned toolchain and one v1.5 resource with a reference-and-synthetic fixture: two mixed-input candidates yielded one retained candidate, and an empty input produced `no_candidates`. The complete-directory receipt covered 91 files and three directories (6,834,680,055 bytes), matched run provenance, and revalidated unchanged after execution. The independent output checker passed. This is not a completeness-accuracy, no-hit, upstream-checksum, all-database or broader scientific validation.

A synthetic DIAMOND resource-preparation pilot exercised native database build/query, complete-directory identity and registration, read-only attachment, existing-version reuse, failed truncated and wrong-checksum downloads, and same-version operation locking. The winner was gated until after the loser cleaned up; the opposite cleanup/publish ordering was not exercised. This tests a toy resource, not an official database or biological annotation.

A synthetic abundance fixture used a verified completed catalog, fresh two-sample BWA/CoverM mapping, and an independent checker for BAM alignments, genuine zero and unmapped reads, and abundance matrices. A fixed release in a separate maintenance exercise passed a new run and 28 recorded product hashes. The injected exercise error was absent from production source. Attempting to resume the exercise run with changed code was rejected before a new attempt or writer; its logs and provenance stayed unchanged, while Snakemake diagnostic/cache entries were added. The new interface regression passed individually and was not part of a repeated full suite. This evidence does not establish biological accuracy or all recovery scenarios.

A fixed Linux release also completed a synthetic catalog check using real BLAST and ANI helpers. Three independent projects each matched the expected clusters, including two concurrent projects on one node sharing a prepared environment; the recorded source and environment content stayed unchanged. This does not establish viral identity, concurrent database behavior or biological accuracy.

- **Environments and external assets:** compare each candidate environment and its direct/transitive versions against the relevant source environment, resolve documented differences, and establish required external scripts, models, databases and their identities. Candidate specifications and a successful solve do not establish compatible execution. CheckV, DeepVirFinder and FAPROTAX helper scripts have been copied unchanged into the internal candidate. DeepVirFinder models and the FAPROTAX database remain external. Versions, dependencies, provenance, licensing and actual use still need review.
- **Resource wiring:** the reviewed fixes dispatch database builders to their tool environments, validate DeepVirFinder model and calibration identities, check VIBRANT HMMs and indexes, and register FAPROTAX as a separate TSV resource. See [resource wiring review](resource-review.md). These fixes and focused tests do not establish clean Linux installation, real resource compatibility, tool execution or scientific validity; those remain for consolidated review.
- **Modules and science:** review migrated source and targeted patches, then determine appropriate clean Linux builds, resource/index checks, real-tool small-input runs and independent scientific comparisons for every selected module. Prior controller/fastp QC evidence does not validate the other modules or full results.
- **Isolation and recovery:** test actual concurrent independent projects and shared resources, interrupted or ambiguous submission recovery, and retained attempt history. Existing synthetic checks do not establish these behaviors under real concurrent operation.
- **Public release:** the user chose to defer the public name, licensing and authorship to a later paper-related decision. Internal migration and review can proceed; public distribution remains unauthorized and third-party rights require review.

## Required failure cases

- Two projects with matching sample names remain isolated; configuration discovery is explicit.
- Schema 1 requires an explicit supported defaults contract; configurations missing it or naming an unknown contract cannot silently inherit current defaults. Migration materializes effective values from an explicitly bound supported contract into a separate configuration and run, with a diff and no overwrite.
- Closed modules do not run through either native or helper entrypoints.
- Same identifiers with different sequence content cannot be silently joined. Optional MAG candidate assembly checks establish membership only in the supplied sequence file; they do not establish historical sample origin, and missing assembly evidence remains `not_verified`.
- Missing IDs are distinguishable from true sparse zeros and from unexecuted modules.
- Same-run science identity changes are rejected; permitted resource retries retain attempt records.
- Installed shared resources stay unchanged during concurrent analyses.
- Downloads, archive traversal, stale locks, wrong checksums, empty resources and invalid indexes fail visibly.
- Code releases remain stable while development and queued jobs coexist.
- Private diagnosis can produce a public minimal reproducer without leaking the full study.

## Scientific regression

Use both comparisons with the selected prior implementation and independently calculable fixtures. Historical output is not an unquestionable oracle. Include positive/negative examples, empty results, candidate overlap, trimming, representative membership and evidence joins. Report method changes separately from migration effects.

## AI forward tests

An independent agent receives only the repository, the relevant skill and a realistic task. Test configuration creation, a missing resource, a small failure diagnosis, patch validation and preparation of a contribution. Inspect produced files/commands; fluent explanations are not proof. Do not provide the expected answer in the test prompt.

## Publication gates

Before a formal release, resolve code/model/test-data licenses, complete citation ownership, validate declared supported environments/resources, run a real scheduler pilot and verify documentation examples. Optional package/container distribution is separate work. Unverified modules may remain visible as development capability but must not be advertised as production-supported.
