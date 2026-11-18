# Goal: audit batch 2, defects with a settled fix (approved 2026-11-18)

Follows the first audit batch (V01, V02, commit `b614e57`). The audit list and its acceptance cases
live in the owner's private notes (`毕设/风险项/10a_ViroStack流程代码审计.md`); progress and hand-over
to the independent re-test go to `10_ViroStack审计进度.md` in the same folder. This goal takes the
items whose fix the audit already states and that need no new method choice from the owner. The owner
approved it ("开工"); an agent works through it without asking again inside the limits below, ticks
the boxes in the same commit as the work, and reports once at the end.

A groupmate will run Stage 2 onward of a finished earlier project in ViroStack, so AMG, MAG and
catalog defects reach real results soon.

## Decisions (approved)

- B2-D1 Defaults stay as they are. Where a fix needs a choice the audit leaves to the study (V08),
  it becomes a setting whose default reproduces today's behaviour, and the output reports the sets.
- B2-D2 A fix that changes a flag, tier, count or column meaning is a defect fix that changes
  results: it gets its own CHANGELOG entry saying which outputs change, separate from refactoring.
- B2-D3 Native tool output stays readable next to the corrected one (DRAM-v flags keep a native
  column), so the old and new values can be compared.
- B2-D4 Every fix comes with a test that fails on the parent commit, written from the audit's
  minimal case. The independent re-test gets the commands to reproduce both sides.

## Tasks

- [x] A1 V06: DRAM-v T flag on the whole scaffold that carries a transposon gene; an existing F is
      kept; `is_transposon` agrees with the flags; the CAZy-suffix fix for A stays. Audit case:
      two genes `F`, `M` on a scaffold with one transposon ORF give `FT`, `MT`.
- [x] A2 V07: a legitimate gene with ordinary DRAM-v context lands in the review tier from the helper
      itself (the outer guard no longer has to stop it); a gene whose coordinates fall in a CheckV
      host flank is not high confidence; the gene's evidence tier and its detection in samples are
      separate columns, so adding or removing samples does not change a gene's tier.
- [x] A3 V08: setting to keep or exclude suspected bacterial carriers in AMG and KEGG summaries
      (default: today's behaviour); the outputs report included, excluded and unknown carriers.
- [x] A4 V09: `amg_gene_count` counts only genes without a non-metabolic flag (the flags stay for
      review); composite KO strings are split into single KOs; per KO, genes, distinct carriers,
      positive samples and maximum TPM come from the same evidence tier.
- [x] B1 V17: `mag_collection` continues when a focus sample has 0 bins (the sample is reported);
      the dRep membership check accepts a MAG removed by dRep's stricter quality filter (60 kb case)
      and still rejects a MAG that vanishes without a recorded reason.
- [x] B2 V16: public catalog comparison uses a valid `-max_hsps` (omit it or a positive value); a
      stored search can be reused for a summary when its search E-value is at least as permissive as
      the summary's (1e-4 search serves a 1e-5 summary; 1e-10 does not; equal values do).
- [x] C1 V28/R18: merge `claude/distracted-cartwright-121593` (RefineM audit planned under `--stage`);
      its change to the removed mp75 recipe moves to the private kit.
- [x] B3 V29 (added 2026-11-18, found by the independent re-test): a recipe with `resources: []`
      gets a `databases.yaml` that parses as an empty mapping, so `check` and `plan` pass.
- [x] Z1 Full `scripts/check.py`, CHANGELOG, risks, work plan; delivery records with commits, tests
      (on the parent and on the fix) and changed definitions written to `10_ViroStack审计进度.md`.

## Limits

No server access, downloads, job submission or pushes. V03, V04 and V22 wait for the owner's
decisions and are not touched. No change to a default setting.

## Stop conditions

- A fix turns out to need a method choice the audit does not settle: record it in `risks.md` and in
  the progress file, leave the code as it is, continue with the other tasks.
