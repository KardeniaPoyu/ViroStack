# Risk register

Open risks for using ViroStack in research, ranked by what blocks or confuses a study. Each row says what
would go wrong, where it stands and the next step. Update a row when its state changes; do not delete a
row, mark it closed with the date and the record that closed it. Work-plan items are in
[work-plan.md](work-plan.md); verification levels are in [../evidence.md](../evidence.md).

## Blocking a paper

| ID | Risk | What would go wrong | State (2026-11-17) | Next step |
|---|---|---|---|---|
| R1 | Most modules have no real-data evidence | Methods could claim analyses that never ran with the real tools and databases; reviewers or readers cannot rely on them | Of 35 modules, a few are at L3 or L4 (see the evidence table); most are `<=L2` (tests and plan comparison only) | Owner names the modules the paper uses; for each, a pilot on the HPC with the real environment, database and representative samples, recorded in the evidence table (asks before submitting jobs or downloading) |
| R2 | Environments may not build on the cluster | Nothing runs; or a hand-fixed environment differs from the pinned one | Pins exist for every environment; CHANGELOG lists fixes awaiting a reinstall (DRAM-v and CONCOCT `setuptools<81`, HUMAnN on Python 3.12) | Build the environments the paper needs from the pin files on the cluster (asks first); record the build in the evidence table |
| R3 | Database versions not fixed before the analysis | geNomad, CheckV, iPHoP, IMG/VR and other releases change classification, completeness and host calls between runs | Every run records the database versions it used (receipts); nothing forces one version per study | Fix the versions for the paper before the production runs and keep them in the project's database file; do not update databases mid-study |

## Making the work confusing

| ID | Risk | What would go wrong | State | Next step |
|---|---|---|---|---|
| R4 | Version drift between runs | The same samples get different results or labels after a tool, database or ICTV taxonomy update | Project lock binds a project to one frozen release; `upgrade` lists what changes; method changes are listed in CHANGELOG | Keep paper runs on the locked release; read the `upgrade` report before accepting one |
| R5 | ICTV taxonomy renames | Taxon names in tables change from year to year; old and new runs disagree on names, not biology | Names come from the database version used (geNomad and others) | Record the database (and so the ICTV release) in the methods; compare runs only on the same release |
| R6 | Which run is "the" result | Several runs, attempts, resumes and extensions of one project; the paper's tables come from an unclear mix | `status` and the provenance records give each result's run, attempt and release | Write down which run the paper's results come from; build every table from that run |
| R7 | Claims beyond the evidence | Host prediction read as infection, AMG annotation as expressed function, bacterial fragments read as viruses | Each module has claims (`config/claims/`, module `claims.yaml`) and contamination flags | Check the claims of each module before writing results; `audit` lists them |
| R8 | Legitimately empty results versus failed steps | A sample without viruses, spacers or 18S looks like a failed step, or a failed step's empty file passes downstream | Header-only tables are not empty; some tools write 0-byte files when they find nothing | Planned (owner, 2026-11-17): add empty-output checks only to outputs that correct data can never leave at 0 bytes, decided per output from the tool's behaviour and real-run outputs (asks before reading server data) |
| R9 | Shared code changes reach many modules | A change to `common.smk`, the MAG setup, `extensions.smk`, the `CTX` context or a shared script changes several modules at once | Plan fingerprints and evidence digests show every affected scenario; reuse compares a module's own rule blocks and the shared blocks next to or naming it | Keep shared changes rare and separate; read the fingerprint report for every scenario it lists |
| R10 | Splitting a step changes its result | A tool whose output depends on all inputs together (clustering, gene-sharing networks, dereplication, statistics over the query set) gives different results when split | Two modules split by query (viral_catalog, euk_rrna) with merge in input order; a general chunking kit is planned with 1 chunk as the default | Allow splitting per step only with a written reason and a test that split and unsplit outputs are equal; for verified modules also a real-data comparison |
| R11 | One iPHoP host per vOTU is not the best-scoring one | `result_summary` reported iPHoP's lowest-scoring host genus where it gave several | Fixed 2026-11-17 (owner: keep the best and every candidate): highest confidence wins, `iphop_candidates` lists all; see CHANGELOG. The source study (mp75) has the old behaviour in its delivered tables and paper analyses | Re-run mp75's host tables and genus-level host analyses with the fix; check the papers' host statements |
| R12 | Fixed thresholds a reader may expect to follow the settings | Methods readers assume a setting controls a choice it does not | `result_summary` picks taxonomy with a fixed 95% identity / 0.85 query-coverage IMG/VR rule (`choose_consensus`), separate from `imgvr_identity_percent`/`imgvr_query_coverage_percent`; dRep's `-comp`/`-con` are now settings: `mag_catalog.dereplication.min_completeness` / `max_contamination`; null (the default) keeps `mag_quality`'s thresholds, so default plans and results are unchanged, and the methods paragraph states the values used and their source. The methods paragraphs state the code's behaviour | Decide whether the `result_summary` rule should be a setting; any change is a method change |
| R13 | Host consensus could not agree across tools | `host_consensus`/`host_sankey` labels were meaningless: "-" counted as a host, different formats never matched | Fixed 2026-11-17 in the new flow (genus-level comparison, no-prediction values ignored). In mp75 the delivered `host_consensus.tsv`, `host_sankey.tsv` and `amg_host_summary.tsv` keep the old behaviour; a downstream network hub table takes its host labels from it | Re-run mp75's branch summary with the fixed logic if those tables are used |

## Open decisions

| ID | Decision | State |
|---|---|---|
| D-C4 | A thin plugin (`plugins/virostack/`, Claude Code and Codex manifests; C4, commit 346b38c) was added although the decision D6 says no plugins for now and to revisit at release | Waiting for the owner: keep it, or revert it until release |
| D-MOD | Use Snakemake's own `module` directive (separate namespaces) | Not now (2026-11-17): every module shares the `CTX` context; would rewrite all modules and their verification. Reconsider after publication if modules are to be shared on their own |
