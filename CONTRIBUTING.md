# Contributing

Start with the [maintenance skill](skills/virome-maintain/SKILL.md); its
[repair-and-release](skills/virome-maintain/references/repair-and-release.md) reference has the
step-by-step procedure for fixes, patch releases and upstream contributions. Contributions may fix
code, improve installation, add a reference adapter or clarify documentation. Keep fixes,
scientific method changes and dependency upgrades in separate, reviewable changes.

A good change has a regression test with synthetic or redistributable data that fails without the
fix (on the wrong value or file, not only on wording), updates the responsible code and its direct
consumers together with configuration, schema, output descriptions and references, and states which
real tools or databases it exercised. Confirm the Git root is this checkout before committing (a
release without `.git` can resolve to a parent repository), and work in a temporary project rather
than a user's `support/` case.

The scientific code and defaults come from an internal source workflow with targeted patches; claim
method equivalence only after a comparison, and keep private identifiers and paths out of public
contributions.

## Interface and method changes

Declare changes to configuration keys or defaults, sequence IDs, result fields or units, candidate
selection, database or model identity, and evidence states, in CHANGELOG.md and in the PR. Recheck
against the latest integration branch before merging: a merge without conflicts can still break a
contract. Environment updates rebuild the environment and compare fixed test inputs; the previous
supported version stays usable for old runs. Upstream inactivity does not justify replacing a tool's
algorithm.

## Public reports

Include the workflow version, module, anonymized configuration, the relevant error excerpt, expected
behaviour and a minimal reproducer. Leave out complete run trees, authentication files, environment
variables and unpublished data, and review a `diagnose` export before publishing it. Before saying a
defect affects upstream, confirm the affected release and compare the source; otherwise mark
applicability as unverified (a training exercise is not evidence of a production defect).

## Local patches and upstream releases

Record the patch commit, base version and issue/PR in the private support case. Retire a local patch
when an upstream release contains an equivalent fix and passes the original reproducer, not when an
issue is closed; keep the old patch release for the provenance of earlier runs.

Public release waits on [license clearance](LICENSE), citation ownership and the gates in
[evidence](docs/development/evidence.md#release-gates).
