---
name: virome-maintain
description: Maintain or repair this Virome Workflow repository, including configuration/output interfaces, tool or database adapters, regression tests, immutable HPC patch releases and upstream contributions. Use for implementation changes rather than routine project configuration.
---

# Maintain Virome Workflow

Bind this skill to the checkout/version being changed. First find the module in [module map](../../docs/development/module-map.md) (generated; `python scripts/module_map.py` refreshes it) and read only the files listed for it: configuration template, rules, scripts, environments, databases, result directories and tests. Then read [architecture](../../docs/development/architecture.md) and [contribution rules](../../CONTRIBUTING.md) as needed. Verified level per module: [evidence](../../docs/development/evidence.md). Do not require private historical workspaces.

## Distinguish the change

- Routine configuration belongs to [virome-use](../virome-use/SKILL.md).
- A refactor preserves computational behavior and identifiers.
- A defect fix requires a reproducer and an explicit expected behavior.
- Tool/database/model versions, thresholds, candidate merging, sequence IDs, field meaning or evidence interpretation are method/interface changes; document and validate them separately.

Check repository state and preserve unrelated edits. A tarball or fixed release may lack `.git`, so verify `git rev-parse --show-toplevel` is the intended source repository before branch, commit or other Git actions; do not accidentally use a parent repository. Use an isolated branch/worktree where needed. Do not edit an immutable release referenced by active or queued tasks.

## Repair a user failure

1. Locate the machine, fixed code release, effective run configuration, failed task and actual writer state. Use relevant logs rather than full run dumps.
2. Create or update the user's private `support/case-id`. Record the base version, observed/expected behavior, evidence and potential impact. For a source or preflight defect with no actual run, record source hashes and mark run, writer and commit fields not applicable rather than inventing them. See [recovery](../../docs/usage/recovery.md).
3. Construct a minimal reproducer. Reproduce the defect before fixing it when feasible. Distinguish valid sparse zeros from missing identifiers, and valid empty searches from missing tool outputs.
4. Patch the responsible code and add a focused regression test. Review direct consumers; a shared parser or ID change can affect much more than one output file.
5. Run the focused tests and relevant DAG/interface checks. Real-tool/environment tests are additional requirements when those interfaces change; a synthetic test is not scientific acceptance.
6. Record exactly which products can be reused and why. Source artifacts must be completed, identity-checked and free of active writes. If unaffectedness cannot be established, do not automatically reuse them.

Never repair by fabricating success receipts, copying workflow state, producing placeholder outputs or relaxing validation to fit a broken result.

## Deploy a validated patch

Freeze a new release with a fixed commit or checksum manifest. Upload it to a new remote release path when that operation is authorized, then compare the deployed manifest and bytes before use. Code, tool or scientific identity changes use a new run. The old release and run remain traceable; uploading new code does not stop old jobs. Only explicitly authorized operations may cancel jobs or mutate remote systems.

Use explicit existing-input bindings for reusable upstream products. Do not overwrite old successful products or change the release path of pending tasks. Scheduling-only retries must stay within the supported resource field policy and retain an attempt record.

## Contribute and retire local patches

Prepare an issue/PR containing the problem, minimal public reproducer, fix, tests and compatibility impact. Do not copy the private support case, credentials, research paths or complete logs into the source repository. Publication/push requires the corresponding task authorization.

Follow the [public report applicability checks](../../CONTRIBUTING.md#public-reports) before describing any defect as affecting upstream or production.

When another contributor has changed the integration branch, recheck affected contracts and run the relevant tests on the combined result. A conflict-free Git merge does not prove semantic compatibility. Public schema/output changes need a version decision and migration notes.

Record the patch commit, applicable base version, deployed release and upstream issue/PR in the private case. Compare with upstream before proposing or applying the patch again. Retire a local patch for future runs only after confirming an upstream release contains the equivalent fix and passes the original reproducer. Keep previous releases available for old runs; do not apply an already merged patch twice.

## Keep knowledge maintainable

Parameters remain in configuration, dependency logic in Snakemake, reference identity in resource definitions/receipts, and results in runs. Update the existing owner document rather than adding a dated parallel README. Add long-lived troubleshooting guidance only when it helps future users recognize and resolve the same failure.

Use [validation levels](../../docs/development/validation.md) in reports. Name what was tested and the remaining gaps. Environment solving, executable availability, real-tool smoke, real Slurm execution and scientific equivalence are separate claims.
