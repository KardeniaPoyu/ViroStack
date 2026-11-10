# Contributing

Start with the [maintenance skill](skills/virome-maintain/SKILL.md). Contributions may fix code, improve installation, add a reference adapter, or clarify documentation. Keep fixes, scientific method changes and dependency upgrades reviewable as separate changes.

1. Identify the workflow version, module and minimal failing request. Confirm the Git root is the intended source checkout before any branch or commit operation; a release without `.git` can otherwise resolve to a parent repository. Preserve other uncommitted work.
2. Reproduce in an isolated user project or temporary directory. A user's private `support/case-id` is not a source folder. For source/preflight problems with no run, record source hashes and mark absent run, writer or commit fields not applicable.
3. Add a regression test with synthetic or explicitly redistributable data. The original failure must be observable; matching wording alone is not a useful test.
4. Change the responsible implementation and direct consumers. Keep configuration, schema, output description and references consistent.
5. Run the focused tests, affected DAG scenarios and public-interface tests when required. State which real tools/databases were and were not exercised.
6. Prepare an issue or PR with problem, reproduction, change, validation and compatibility impact. Push/open the PR only when the task includes that authorization.

Substantial scientific code and defaults were retained from a source baseline, with targeted patches. Review the private baseline/patch ledger when available; do not claim method equivalence without comparison, or copy private identifiers and paths into a public contribution. Ownership, attribution and third-party license clearance remain release gates.

## Interface and method changes

Declare any changes to configuration keys/defaults, sequence IDs, result fields/units, candidate selection, database/model identity or evidence states. A Git merge without conflicts does not establish scientific or interface compatibility. Revalidate against the latest integration branch before merging.

Environment updates must rebuild the relevant environment and compare fixed test inputs. Upstream tool inactivity is not permission to replace its algorithm. Keep the previous supported version usable for old runs.

## Public reports

Include the workflow version, selected module, anonymized configuration, relevant error excerpt, expected behavior and a minimal reproducer. Do not attach complete run trees, authentication files, all environment variables or unpublished biological data by default. Review a diagnostic export before publishing it.

Confirm the affected release and compare the local source with upstream before asserting that a defect applies there. Mark upstream applicability as unverified when evidence is missing; a training exercise alone is not evidence of a production defect.

## Local patches and upstream releases

Record the patch commit, base version and issue/PR in the private support case. Do not retire a patch just because an issue was closed. Confirm the upstream release contains an equivalent fix and passes the original reproducer. Start new runs from that release; keep the old patch release available for previous run provenance.

Publication is gated on [license clearance](LICENSE) and [validation](docs/development/validation.md). Third-party code, models and data require their own source and redistribution review.
