# Recovery, diagnosis and patch releases

First identify the machine, code release, effective run configuration, scheduler job and actual writer state. Use the recorded configuration for the failed run, not only the editable configuration that may have changed afterwards.

| Change | Action |
|---|---|
| Same code, inputs and science settings; transient failure | Retry the same run with a new attempt record |
| Permitted scheduler memory/runtime adjustment | Retry the same run and retain the resource difference |
| Code, tool parameter, model, input or database identity changes | New release/run, explicit reuse of proven unaffected products |
| Additional analysis module | New run, explicitly attach completed upstream products |
| Files moved with identical content | Verify identity before rebinding paths |

Thread changes are not automatically method-neutral. A tool's numerical behavior or internal algorithm may depend on parallel execution. Only documented execution-only settings may bypass a new science identity.

## Private support cases

Store diagnosis in `project/support/case-id/`, including a short `case.md`, structured diagnostics, selected log excerpts, a minimal reproducer and validation results as needed. Link to the original run; do not duplicate its entire tree.

```bash
python scripts/pipeline.py diagnose --project /data/study-a --run /data/study-a/runs/catalog-001 --case case-001
```

Inspect the generated diagnostics before any external disclosure. Full environment dumps, credentials and unpublished data are not diagnostic defaults. Public reports use a separately reviewed minimal reproducer.

## Repair sequence

1. Preserve evidence and determine whether the old job is still writing. Do not blindly unlock, cancel or resubmit.
2. Classify input/configuration, resource, environment, implementation or method failure.
3. Reproduce the failure in isolation and define a focused regression check.
4. Patch a development checkout/branch, never the release used by active or queued jobs.
5. Review affected shared functions, identifiers, inputs and outputs. Reuse is justified by provenance and tests, not by an AI assertion that something is unaffected.
6. Build a fixed patch release, verify deployed bytes, and use a new run when execution identity changed.
7. Import only completed, verified products without active writers. Never copy `.done`, PASS files or workflow state to simulate execution.

Changing a job state or a success marker is not a scientific repair. If the tool produced a legitimate empty result, record that state; if it omitted expected output, investigate rather than inventing an empty file.

## Upstream contribution and patch retirement

The private case records base version, patch commit, local release, validation and upstream issue/PR. Submit only authorized, reviewable, non-private material. When upstream releases the fix, verify the actual release contains an equivalent patch and passes the original reproducer before retiring the local patch for new runs. Existing runs keep their original code identity and patch release.

For externally supplied executable source, provide an independent, self-contained source directory. The configuration snapshot fixes its file names and contents and jobs verify that directory at startup; it does not copy the tool directory. Dependencies loaded dynamically from outside it are not automatically discovered: include them in the controlled directory or separately in the controlled environment. The run-identity protocol has changed; do not directly resume a run recorded under the old identity protocol.
