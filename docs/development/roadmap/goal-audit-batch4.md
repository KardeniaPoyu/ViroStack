# Goal: audit batch 4, owner decisions on R24-R27 and the re-test findings V30-V32 (decided 2026-11-19)

Follows `goal-audit-batch3.md`. The audit list lives in the owner's private notes
(`毕设/风险项/10a_ViroStack流程代码审计.md`, rows V30-V32 added by the independent re-test of batch 2);
progress and the hand-over to the re-test go to `10_ViroStack审计进度.md` in the same folder. On
2026-11-19 the owner chose, item by item in four question dialogs, how each open point of risks R24-R27
and each of V30-V32 is handled (decisions below). Work starts when the owner says so; then an agent
works through this goal without asking again inside the limits below, ticks the boxes in the same
commit as the work, and reports once at the end.

## Decisions (2026-11-19)

Catalog and candidates (R24):

- B4-D1 The paper's catalog recompute with `ani_method: unique_columns` (B3-D2): the coordinator writes
  the job script and the acceptance steps (Codex's 595-pair replay: 583 pass, 12 fail, the three-HSP
  pair flagged order-sensitive) into the owner's private Stage 2 reanalysis project; the owner reviews
  and submits it on the cluster. Nothing is submitted from here.
- B4-D2 Every region cut from a CheckV parent gets the second CheckV pass, single-region proviruses
  included, so every candidate's quality row describes the region itself. Method change: candidate
  quality and selection change; it takes effect with the catalog recompute.
- B4-D3 Order-sensitive pairs: `pair_ani_audit.tsv` moves from `work/` to `results/viral_catalog/`;
  the methods text and the catalog summary state how many pairs are order-sensitive and whether any
  changes a cluster.
- B4-D4 The gap-column rule stays (a gap column is judged by its own side's position); the methods text
  states it.

Abundance and AMG (R25, V30-V32):

- B4-D5 The unprefixed `results/viral_abundance/votu_*.tsv` matrices carry the run's default policy;
  every policy also has its own subdirectory. A run without a recorded `default_policy` is read as
  `breadth_filtered`, its default at the time (this replaces the `SEN003` refusal for such runs).
  Interface change: CHANGELOG, data dictionary, every consumer.
- B4-D6 V30: every AMG deliverable (gene evidence, KO summary, carrier and host tables) takes its
  detection, positive samples and maximum TPM from the abundance `amg_evidence` binds (by default the
  run's default policy) and names that policy in the table; a configuration that binds
  `result_summary` to a different abundance for these tables stops with a coded error and a NEXT step.
  Acceptance as in the audit row: two samples, one catalog, two abundance sources.
- B4-D7 V31: `annotation.tsv` reports DRAM-v flagged genes, metabolic genes and genes counted as AMG in
  three columns; `amg_host_summary.tsv` contains only carriers with at least one gene counted as AMG and
  states the carrier's best evidence tier; a T-only carrier is tested.
- B4-D8 V32: `checkv_region` separates "in a host region", "in a viral region", "no host region marked"
  and "not checked". Without CheckV region coordinates, a gene on a carrier with CheckV contamination
  above 0 is `review`, not `high_confidence`; contamination NA keeps the gene's tier and is written as
  unknown (as B3-D4 does for selection).

Taxonomy and hosts (R26):

- B4-D9 IMG/VR taxonomy keeps the designated best target; "any qualifying target" stays an extra column.
- B4-D10 When geNomad gives no family and PhaBOX gives one, the consensus takes PhaBOX's family if the
  two do not conflict at class; the table names the source of the family. Method change (more vOTUs get
  a family).
- B4-D11 Host consensus keeps comparing genera without the GTDB suffix; the native names stay in the
  table.
- B4-D12 MAG function annotation gets a setting for its MAG set: the high-quality-marker subset
  (default, today's behaviour) or all representatives; the tables state the set and its denominators.

Other branches (R27):

- B4-D13 V18 spacer thresholds stay (95 %, at most 1 difference, one end base may be missing, gaps
  count as differences); the methods text states them.
- B4-D14 V25: reports and table headers call HMM and ResFinder rows similarity hits; a new setting
  applies a profile database's own gathering cutoff where it has one (off by default, so default
  results do not change).
- B4-D15 IMG/VR searches in new runs write `btop`, and IMG/VR identity counts each query and each
  target base once (the V03 method); a stored search without `btop` keeps query-side counting and says
  so. The paper's stored IMG/VR search is not rerun.
- B4-D16 Smaller items, as recommended: (1) V19 keeps flagging sets the 10-target cap may have cut;
  (2) V24 splits ICTV cells holding several accessions, and a different accession version still matches
  and is labelled; (3) the KO table's `gene_count` counts every gene with that KO (flag-excluded ones
  included) next to `amg_gene_count`; (4) KEGG module completeness from explicit components is not
  added; (5) a region the second CheckV pass still calls proviral is flagged, not cut again; (6)
  `sample_summary` counts final candidates, not parents; (7) methods regenerated for an earlier run
  describe that run's own abundance method; (8) the figures' abundance panel shows the new default; (9)
  the `viral_abundance` evidence row keeps L4 only if the real run's CoverM settings equal the new
  default, otherwise L3; (10) producer state words aligned with `status`, `status` finds
  microbial_profiles' nested status files, `export` always copies `mag_catalog/mag_quality.tsv`, and
  `anicalc_script` set under `unique_columns` gives a warning.

## Tasks

Each task: tests that fail on the goal commit and pass after (shown on the parent tree), one CHANGELOG
entry per audit or risk ID saying which outputs change, plan fingerprints updated only with a stated
reason.

- [x] C1 Catalog and candidates: B4-D2, B4-D3, B4-D4 (methods text), B4-D16 (5), (6) and the
      `anicalc_script` warning of (10).
- [x] A1 Abundance interface: B4-D5, B4-D16 (7), (8), (9).
- [x] E1 AMG: B4-D6 (V30), B4-D7 (V31), B4-D8 (V32), B4-D16 (3).
- [x] T1 Taxonomy and comparison: B4-D10, B4-D15, B4-D16 (2).
- [x] M1 MAG: B4-D12, the `mag_quality.tsv` export of B4-D16 (10).
- [x] O1 Other branches: B4-D14, the state words and status discovery of B4-D16 (10).
- [x] S1 Server job for the paper's catalog (B4-D1), written into the private reanalysis project, not
      submitted.
- [x] I2 Integration follow-ups found while merging C1-O1 (added 2026-11-19): `export` copies
      `pair_ani_audit.tsv` (B4-D3 made it a delivered result); the methods draft of a run whose
      viral_quality decisions predate B4-D2 describes that run's region rule, as B4-D16 (7) does for
      abundance.
- [x] Z1 Merge, full `scripts/check.py`, risks (R24-R27 closed or narrowed), work plan, delivery
      records with commits, tests and changed definitions in `10_ViroStack审计进度.md`.

B4-D9, B4-D11, B4-D13 and B4-D16 (1), (4) change no code; they are recorded in the risks and the methods
text.

## Limits

No server access, downloads, job submission or pushes. A default changes only where B4-D2, B4-D5,
B4-D6, B4-D8, B4-D10 or B4-D15 says so. No change to V13's priority values beyond B4-D10, nor to V18's
thresholds.

## Stop conditions

- A fix needs a method choice these decisions do not settle (for example PhaBOX output that gives no
  class to check B4-D10 against): leave that part, describe it in the report, continue with the rest.
  The coordinator records it in `risks.md` and the progress file.
