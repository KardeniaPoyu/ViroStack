# Goal: generic import from an earlier workflow's run (approved 2026-11-18)

Follows `goal-mp75-handoff.md`. The owner decided (2026-11-18) that knowledge of one private source
workflow (mp75: its directory layout, its settings, its file names) does not belong in ViroStack,
which will be published. ViroStack keeps a generic mechanism; the mp75-specific files go to the
private migration kit outside the repository. The owner approved this goal; an agent works through
it without asking again inside the limits below and reports once at the end.

## Decisions (approved)

- G-D1 `init --recipe` also accepts a path to a recipe file outside the checkout. The generated
  configuration records the file's path and SHA-256 in its opening comment.
- G-D2 `init --import-layout LAYOUT.yaml --from-run DIR --from-stage NAME` replaces `--from-mp75`.
  The layout file is data: per-sample path templates (reads, contigs, viral candidates and their
  provenance table), optional fallbacks with a condition read from a table, the stage completion
  marker and how to read it, run-level products (catalog, clusters, members, abundance matrices),
  and the modules each stage replaces. All checks of the mp75 importer stay, expressed generically;
  error codes get a generic family; the import record is `PROJECT/inputs/imported-from-NAME.json`.
- G-D3 The databases listed for the user are derived from what the generated configuration really
  needs (the logic `check` uses), not from a hand-written module-to-database table.
- G-D4 Removed from the repository: `--from-mp75`, `control/mp75_import.py`, the `mp75-compatible`
  recipe, its comparison page, tests and fingerprint scenario, and every user-facing mention (README,
  quick start, config README, skills, llms.txt, mkdocs). The unreleased CHANGELOG entries are
  rewritten to describe what remains. Development notes (`docs/development/`) may keep history.
- G-D5 The mp75 layout file, the mp75 recipe, its comparison table and a mock-run self-test live in
  `毕设/风险项/07_mp75迁移到ViroStack/` (private, outside this repository).

## Tasks

- [x] I1 `init --recipe PATH` (G-D1) with tests (path recipe works, hash recorded, bad file refused).
- [x] I2 Generic layout import (G-D2, G-D3): code, layout schema documented in `docs/usage/`, tests
      with a fictional earlier workflow (two stages, a fallback with a condition, an empty-candidates
      rule, pilot subsets), the DRAM-v-context case for virsorter2, overwrite refusal, unchanged
      source files. Every check of `tests/test_mp75_import.py` keeps an equivalent.
- [x] I3 Remove the mp75-specific parts (G-D4); `staged-runs.md` keeps a generic "coming from
      another staged workflow" note without mp75 names.
- [x] I4 Kit (G-D5): `mp75-layout.yaml`, `mp75-compatible.yaml`, the comparison table, a mock mp75
      run builder and a self-test that runs `init --import-layout ... --recipe ...`, `check` and
      `plan` for stage1 and stage2; the kit README uses the new commands.
- [x] I5 Full `scripts/check.py`, CHANGELOG, work plan, risks; one report.

## Limits

No server access, downloads, job submission or pushes; no change to any module's rules or method.
The R18 fix (branch `claude/distracted-cartwright-121593`) is not merged here: the owner decides.
