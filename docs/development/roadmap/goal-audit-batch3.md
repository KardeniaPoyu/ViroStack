# Goal: audit batch 3, owner decisions on catalog, abundance and candidates, and the rest of the audit (approved 2026-11-19)

Follows `goal-audit-batch2.md`. The audit list lives in the owner's private notes
(`毕设/风险项/10a_ViroStack流程代码审计.md`); progress and the hand-over to the independent re-test go
to `10_ViroStack审计进度.md` in the same folder. On 2026-11-19 the owner chose, item by item, the
decisions below (risks R21-R23) and asked for the remaining audit items to be fixed the same way as
batch 2. An agent works through this goal without asking again inside the limits below, ticks the
boxes in the same commit as the work, and reports once at the end.

## Decisions (approved 2026-11-19)

- B3-D1 V03, vOTU clustering: a ViroStack pair-ANI computation where every query and every target
  base is used at most once. HSPs (E-value filter as today) are taken in a fixed order (bitscore
  descending, then length, qstart, sstart) and expanded to alignment columns from BLAST's `btop`; a
  column is accepted only when neither its query nor its target position was used. ANI = identical
  columns / accepted columns, gap columns included (BLAST's pident convention); qcov and tcov =
  distinct query or target positions in accepted columns / length; strands follow the target
  coordinates. It is the default for new runs (`ani_method: unique_columns`); the vendored CheckV
  `anicalc` stays as `ani_method: checkv_anicalc` to reproduce earlier catalogs. Pairs whose outcome
  at the clustering thresholds changes with another valid order are flagged in a per-pair audit
  table. The upstream CheckV rule "stop accumulating once coverage is full" is not adopted (the new
  method already counts each base once). BLAST output gains `btop` and is read by column name.
  Method change: CHANGELOG, licensing notes, methods text, evidence row.
- B3-D2 The paper's catalog is recomputed in full with the new method. That needs a server job; the
  agent writes no job and submits nothing; the owner approves the submission separately.
- B3-D3 V04, abundance: the default policy becomes CoverM `primary` (identity 90 %, aligned 75 %,
  mapq 0, breadth 0.75), the method the paper's production Stage 2 used. `breadth_filtered` stays as
  a policy and counts only primary alignments (secondary and supplementary records excluded), one
  count per read as today. R14: the RPKM and TPM denominators are stated in the data dictionary; the
  numbers are not changed. Method change for every new run.
- B3-D4 V22, candidate selection: a CheckV parent with several viral regions is split into its
  regions, and the regions are run through CheckV again so each region has its own quality row (tied
  to the parent by coordinates, like geNomad provirus regions in V02). A CheckV contamination of NA
  keeps today's selection but is written as unknown in a column. Tool support is also counted by
  overlap on the parent contig (a whole-contig call and a region call of the same parent share
  support) in a new column; the selection rule is unchanged.
- B3-D5 AMG: the two tiers (`high_confidence`, `review`) and `detected_in_samples` stay; a gene
  overlapping a CheckV host region by 1 bp or more stays out of high confidence; the KO summary
  counts only genes with `counted_as_amg_gene` in both tiers (other genes stay in `genes.tsv`).
- B3-D6 dRep: `mag_catalog.dereplication` refuses 0 for `min_completeness` and `max_contamination`
  with a coded error that says dRep would skip the filter (use 100 to switch the contamination
  filter off).
- B3-D7 The remaining audit items (V10-V15, V18-V21, V23-V27) are fixed as their audit rows state.
  V13's classification priority and V18's spacer thresholds keep today's values; only the
  computation is fixed, and the owner is asked about the values separately.

## Tasks

Each task: tests that fail on the goal commit and pass after (shown on the parent tree), one CHANGELOG
entry per audit ID saying which outputs change, plan fingerprints updated only with a stated reason.

- [x] K1 V03 (B3-D1): `build_catalog.py` BLAST output with `btop`, parsing by column name, new
      pair-ANI script and per-pair audit table, `viral_catalog.ani_method` (default `unique_columns`),
      `aniclust` unchanged; tests for duplicate HSPs, adjacent slight overlap, reverse strand, gaps,
      95.00/85.00 boundaries, the audit toy case (94.00 vs 96.67) and an order-sensitive pair;
      methods text, `licensing.md`, evidence row for `viral_catalog` handled honestly.
- [x] Q1 V22 (B3-D4): multi-region CheckV parents split and re-run through CheckV per region; NA
      contamination written as unknown; overlap support column; tests for one region, two regions,
      caller-trimmed regions and NA.
- [x] Q2 V04, R14 (B3-D3): default policy CoverM `primary` in config and every consumer that reads
      the default; `breadth_filtered` counts primary alignments only (test with a small BAM holding
      secondary and supplementary records: counts, breadth, depth and TPM); data dictionary states
      denominators; V05's note on from-reads vs production methods updated.
- [x] S1 V09/R21 follow-up (B3-D5): KO summary counts only `counted_as_amg_gene` genes. V10 KEGG
      category sums deduplicate carriers and the detail table's repeated fields are explained. V13
      IMG/VR reports the designated best target and any qualifying target, and overlapping HSPs no
      longer double-weight identity (priority values unchanged). V14 host consensus reports source
      count, candidate count and native taxon names separately. V15 virus-MAG summary counts unique
      edges apart from sample rows. Retire or narrow the optional source-comparison tests in
      `tests/test_evidence.py` that the batch-2 fixes made obsolete.
- [x] M1 MAG: V11 (ORF/function denominators per MAG set; KO from eggNOG `KEGG_ko`, not the seed
      ortholog; not run / run without hit / KO / seed-only kept apart), V12 (methods text for MAG
      CoverM relative abundance), B3-D6 (dRep 0 refused), `filter_reason` in
      `candidate_to_representative_all.tsv`.
- [x] O1 Other branches: V18 (spacer coverage from query coordinates, thresholds unchanged), V19
      (SILVA coverage from coordinates; ties beyond the target cap reported), V20 (inStrain
      `min_coverage` reaches `compare` or is disclosed), V21 (paired FASTQ mate check from `/1` `/2`
      and other mate markers), V23 (sensitivity accepts NA diversity values), V24 (ICTV accession
      with and without version; one-to-many shown), V25 (thresholds, source columns and report terms
      of the functional screens), V26 (Kraken2/MetaPhlAn/HUMAnN units and denominators stated and
      checked), V27 (`export` lists the missing tables, including the batch-2 carrier tables; report
      status from producers; DefenseFinder empty proteins, gene-sharing and public comparison on an
      empty catalog end in a stated empty result).
- [ ] I1 Integration follow-ups found while merging K1-O1 (added 2026-11-19): `mag_virus_integration`
      counts eggNOG/KOfam KOs apart from seed-ortholog-only annotations (M1 changed the MAG function
      table); `export` lists `virus_mag_edges.tsv`, `kegg_layer_totals.tsv`,
      `mag_function_status.tsv`, `mag_function_summary.tsv`; `status` and stage acceptance read a
      producer `status.json` that writes `status` instead of `state`; `control/audit.py`,
      `control/sensitivity.py`, `scripts/acceptance.py` and `examples/mock15/compare.py` read the run's
      default abundance policy (B3-D3) instead of the unprefixed breadth_filtered matrices; diagrams
      that still name `anicalc` as the clustering method.
- [ ] Z1 Merge, full `scripts/check.py`, risks (R21-R23 closed or narrowed), work plan, delivery
      records with commits, tests and changed definitions in `10_ViroStack审计进度.md`.

## Limits

No server access, downloads, job submission or pushes. No change to V13's priority values or V18's
thresholds. A default changes only where B3-D1, B3-D3 or B3-D6 says so.

## Stop conditions

- A fix needs a method choice these decisions do not settle: leave that part, describe it in the
  report, continue with the rest. The coordinator records it in `risks.md` and the progress file.
