# Goal: finish pillar 6 and make every feature usable by agents (approved 2026-11-17)

The owner approved this goal as a whole on 2026-11-17. An agent works through it in order without asking
again, inside the limits below, and reports at the end (or when a stop condition is hit). Progress is
recorded by ticking the boxes in this file in the same commit as the work.

## Already decided by the owner (do not ask again)

- All 35 built-in modules live in `modules/<name>/`; shared code stays in shared files
  (`common.smk`, `genes.smk`, `databases.smk`, `annotation.smk` DRAM-v correction, `extensions.smk`
  `EXT_SCRIPT`, `mag.smk` MAG setup). Snakemake's own `module` directive is not used now.
- Reuse compares a module's own rule blocks and the shared blocks next to or naming it (M5).
- Chunking (split one step into N pieces run on many nodes, merged in input order) is for new and old
  modules. The chunk count is a module parameter, default 1, registered as operational; with 1 chunk
  the plan is identical to today (fingerprints and evidence digests unchanged). The count comes only
  from the project configuration (`--set-scatter` is refused). A step may be chunked only with a written
  reason that its result does not depend on the split and a test that split and unsplit outputs are equal.
- Timing records (`benchmark:`) are added to every rule; this changes no command.
- Empty-output checks (`ensure(..., non_empty=True)`) only on outputs that correct data can never leave
  at 0 bytes, decided per output; anything undecided is listed, not checked.
- Agent skills must cover every feature, so an agent uses existing tools instead of writing new ones.

## Tasks

- [x] T1 Finish E3: cut the 5 MAG modules out of `mag.smk` (from the end). Accept: rule text identical apart
      from headers, fingerprints of all MAG scenarios identical, quick checks and targeted tests pass.
- [x] T2 Risk register `docs/development/roadmap/risks.md` (blocking risks, confusing risks, open decisions),
      linked from the work plan and the maintain skill.
- [x] T3 Chunking kit: a CTX helper for the chunk count, shared split (FASTA, order kept) and merge (tables,
      order kept, one header) scripts, `--set-scatter` refused, a conformance rule (a chunk parameter is
      registered as operational and defaults to 1), a test helper that compares split and unsplit outputs,
      and an example in `examples/modules/`. Accept: tests fail without the kit; plan unchanged.
- [x] T4 Survey of old modules' heavy steps: a table (module, rule, tool, splittable yes/no/check, reason) in
      `docs/development/chunking-survey.md`. No module is changed in this task.
- [x] T5 Timing records: `benchmark:` on every built-in rule, one module per commit. Accept: commands and
      environments unchanged in every fingerprint scenario; evidence digests unchanged (if a digest changes
      only because a benchmark path appears, record why in the commit and the evidence row).
- [x] T6 Empty-output survey: for every built-in output, whether a correct run can leave it at 0 bytes
      (from the tool's behaviour, the code and test fixtures), in `docs/development/empty-outputs.md`.
      No check is added in this goal: confirming a row needs real-run outputs on the server (not done here).
- [x] T7 Skills: the maintain skill gets a verification toolbox (what to run after which change, what each
      check proves and does not), module directories (adding a module, moving one), chunking, the Snakemake
      features in use and where (benchmark, ensure, stages, group jobs, scatter-gather, profiles), reuse rules
      and the risk register; the use skill gets chunk counts, job grouping and where timing records are.
      A test checks that every command, file and parameter a skill names exists.
- [x] T8 Full check (`scripts/check.py`), work plan and CHANGELOG updated; one report to the owner.

## Not done in this goal (owner decides after it is complete)

The owner is away; anything below is not done at all, only recorded in the final report:

- Logging in to or reading from the server, building environments there, downloading databases,
  submitting or cancelling jobs, sending data anywhere, deleting results, pushing, opening a PR.
- Changing what a verified module computes (any change beyond timing records and an inactive chunk path).
- Anything that is a method change (tool, version, threshold, database, identifier, column meaning).

## Stop conditions

Stop and report instead of working around it: a check or test fails and the cause is not understood; a
fingerprint shows a changed command or environment; an evidence digest changes for a reason other than
the one stated in T5. A task that would need anything under "Not done" is skipped and listed, and
the work goes on with the next task.

## Result (2026-11-17)

All tasks done on branch `upgrade/wave-0` (not pushed). Full check: 1150 tests passed (7 skipped), plan
fingerprints 43/43 identical to the recorded baseline, evidence digests 9/9, `All checks passed.`

Not done, for the owner to decide (nothing below was started):

- Real-data verification of the modules the paper uses (risk R1), environment builds on the cluster (R2),
  fixing database versions (R3): all need the server.
- Empty-output checks: the survey lists 298 outputs; confirming the "likely no" and "unknown" rows needs
  real-run outputs from the cluster.
- Turning chunking on for any built-in step: each needs its equal-when-split test, and verified modules a
  real-data comparison on the cluster.
- The C4 plugin versus decision D6 (risk register, open decisions).
- Pushing the branch.
