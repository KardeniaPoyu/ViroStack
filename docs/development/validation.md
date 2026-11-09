# Validation and release gates

This migration is a development candidate. No clean Linux environment build, complete reference construction, real Slurm pilot or full scientific acceptance has been claimed for this checkout. Local synthetic tests establish only the behaviors they execute.

## Verification levels

1. Configuration/schema and interface checks.
2. DAG construction and disabled-module/external-input checks.
3. Clean environment construction and actual program invocation.
4. Resource content/index compatibility and real-tool small-input tests.
5. Representative complete local and Slurm paths.
6. Scientific result comparison and independent input/output checks.

Record each module's exact version, input, resource identity, execution environment, result and remaining limitations when promoting its support state. Do not use one whole-workflow PASS to hide untested optional modules.

## Required failure cases

- Two projects with matching sample names remain isolated; configuration discovery is explicit.
- Closed modules do not run through either native or helper entrypoints.
- Same identifiers with different sequence content cannot be silently joined.
- Missing IDs are distinguishable from true sparse zeros and from unexecuted modules.
- Same-run science identity changes are rejected; permitted resource retries retain attempt records.
- Installed shared resources stay unchanged during concurrent analyses.
- Downloads, archive traversal, stale locks, wrong checksums, empty resources and invalid indexes fail visibly.
- Code releases remain stable while development and queued jobs coexist.
- Private diagnosis can produce a public minimal reproducer without leaking the full study.

## Scientific regression

Use both comparisons with the selected prior implementation and independently calculable fixtures. Historical output is not an unquestionable oracle. Include positive/negative examples, empty results, candidate overlap, trimming, representative membership and evidence joins. Report method changes separately from migration effects.

## AI forward tests

An independent agent receives only the repository, the relevant skill and a realistic task. Test configuration creation, a missing resource, a small failure diagnosis, patch validation and preparation of a contribution. Inspect produced files/commands; fluent explanations are not proof. Do not provide the expected answer in the test prompt.

## Publication gates

Before a formal release, resolve code/model/test-data licenses, complete citation ownership, validate declared supported environments/resources, run a real scheduler pilot and verify documentation examples. Optional package/container distribution is separate work. Unverified modules may remain visible as development capability but must not be advertised as production-supported.
