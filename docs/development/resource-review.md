# Resource wiring review

The preparation DAG selects its environment by builder: core Python for no build, DIAMOND for protein indexes, BLAST for nucleotide indexes, and HMMER for profile indexes. Each environment declares the registry parser dependency. Tool-version and environment solving remain separate checks.

The DeepVirFinder model registration contract requires one direct-child checkpoint and one matching `Y_pred`/`Y_true` pair for each supported size. The registration receipt records all twelve files; execution rechecks their selection and identity. This contract is stricter than the unchanged vendor script's missing-calibration fallback. A previously registered incomplete receipt must be replaced after validating the complete resource.

The VIBRANT reference contract checks the three named source HMMs and their four index files. FAPROTAX is a separately versioned manual resource; the bundled script version does not identify the database version. Its adapter accepts TSV and rejects BIOM. These structural checks do not establish tool operation or scientific validity.
