# Repairing a user's failure, patch releases and upstream contributions

Read this when: a user's run failed because of a defect in the workflow, you must build and
deploy a patched release, or you prepare an issue or pull request.

You need:
- The user's run directory `RUN`, its project directory, and the machine it lives on.
- Output of `python scripts/pipeline.py status --run RUN --json` (see
  [failures-and-recovery](../../virome-use/references/failures-and-recovery.md) for reading it).
- A development checkout or branch that is NOT the release used by any active or queued job.
- The user's permission for anything remote: uploads, job submission, cancellation, publishing.

Background: [recovery](../../../docs/usage/recovery.md), [contributing](../../../CONTRIBUTING.md).

## Steps

1. Preserve evidence. Check whether the old run is still writing (`status`: `guard`, `phase`).
   Do not unlock, cancel, resubmit or delete anything.

2. Find the facts: machine, frozen release (`identity.release` in status; compare it with the checkout
   you are about to edit), the run's recorded
   configuration (the frozen snapshot, not only the editable file), failed rule, wildcards and logs.

3. Create the private support case in the user's project:

   ```bash
   python scripts/pipeline.py diagnose --project PROJECT --run RUN --case case-001
   ```

   It writes the standard bundle (`summary.md`, `status.json`, `snakemake-log-tail.txt`,
   `environment.json`, `config-diff.json`; see `docs/usage/recovery.md`). Fill in the
   "Repair notes" section of `summary.md`: base version, observed versus expected behaviour,
   evidence, possible impact. For a defect with no run (source or preflight), write a
   `case.md` by hand with source hashes and "not applicable" for run, writer and commit fields.

4. Classify the failure: input/configuration, resources (memory/time), environment,
   implementation defect, or method problem. Only implementation and method problems need code.
   Configuration and resource problems go back to [virome-use](../../virome-use/SKILL.md).

5. Build a minimal reproducer with synthetic data in a temporary directory or a test. Run it on
   the unpatched code and confirm it fails for the reported reason.

6. Patch the responsible code in the development checkout. Review direct consumers: a shared
   parser, ID or table change can affect many outputs. Follow
   [snakemake-rule-conventions](snakemake-rule-conventions.md) for rule changes.

7. Add the reproducer as a regression test, run it against the unpatched code and confirm it fails, then
   run the suite ([testing](testing.md)). A method change gets a `CHANGELOG.md` entry and its own commit.
   Name the tests run and the levels reached.

8. Decide what may be reused, and write the reason down in the case:
   - Reusable: completed products that are identity-checked, have no active writer, and are
     shown (by provenance and tests, not by your opinion) to be unaffected by the patch.
   - Not reusable: anything produced by the changed code, or anything you cannot show is unaffected.
   Reuse goes through `extend` or explicit `inputs` bindings, never by copying `.done`, PASS
   files or Snakemake state.

9. Freeze a new release from the patched checkout (outside the source tree):

   ```bash
   python scripts/pipeline.py release --output /data/study-a/.workflow/releases
   ```

   It prints the new release path. Verify a release (also after copying it to another machine):

   ```bash
   python workflow/scripts/control/release.py --verify RELEASE_PATH
   ```

   Upload only to a NEW remote release path, and only when the user has authorized it. Never
   overwrite or rename the release of queued or running jobs; uploading new code does not stop old jobs.

10. Start a NEW run for the patched code: a new `run.directory` in the configuration, then
    `check`, `plan`, `run` from the new release. Code, tool or science changes always mean a new
    run. A scheduling-only retry (memory/runtime) of the old run keeps its attempt history.

## Contributing upstream

1. Prepare: problem, minimal public reproducer, fix, tests, compatibility impact (config keys,
   defaults, IDs, output fields, states). Do not copy the private case, credentials, research
   paths or full logs.
2. Check the [public report rules](../../../CONTRIBUTING.md#public-reports) before claiming that a
   defect affects upstream or production; without evidence, mark applicability "unverified".
3. If the integration branch moved, re-check affected contracts and rerun relevant tests on the
   combined result: a conflict-free merge can still break a contract.
4. Push or open a PR only with explicit permission.

## Retiring a local patch

Record patch commit, base version, deployed release and upstream issue/PR in the private case.
Retire the local patch for NEW runs only after an upstream release contains an equivalent fix and
passes the original reproducer. Keep old releases available for old runs. Never apply an already
merged patch twice.

Success receipts, workflow state and outputs always come from a real run, and validations are
fixed rather than relaxed: the next reader trusts them.
