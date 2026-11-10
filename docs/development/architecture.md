# Architecture and responsibility

The single scientific DAG is `workflow/Snakefile` plus its rules. The control helpers load explicit project configuration, inspect inputs, fix execution identity, build code releases and collect private diagnostics. They do not implement a second scheduler.

Module inputs resolve to enabled producers or explicit external products. External inputs remain read-only and do not imitate internal successful outputs. Module rules append selected formal outputs to the aggregate target. Shared gene prediction and other necessary internal steps are implementation details with declared prerequisites, not additional experiment-stage permissions.

Code releases contain executable source and configuration/asset specifications, never reads, installed environments or database contents. Actual resource identity is recorded separately. Queued and running tasks reference the fixed release, including helper scripts; developer worktree changes must not leak into it.

Run identity distinguishes scientific inputs/settings/resources from permitted scheduling retries. Configuration and output protocols carry versions. Public interface changes come with tests of direct consumers and explicit migration semantics. Configuration has no hidden overlay hierarchy.

## Where information belongs

| Information | Owner |
|---|---|
| Editable parameters and defaults | module configuration |
| Configuration composition and path semantics | config/README.md |
| Execution dependency | rule input/output declarations |
| Environment and reference preparation | envs/ and resources/databases/ |
| Actual executed versions and inputs | run/provenance/ |
| Scientific references and output meaning | docs/modules/ and docs/references/ |
| Private diagnosis and patch tracking | user project/support/ |
| Reusable fix and regression test | source implementation and tests/ |
| Step-by-step procedures | skills/*/references/ |
| Concepts and reference tables (outputs, states, errors, resources) | docs/usage/ |
| What has been verified, at which level | docs/development/evidence.md |

Each fact has one owner; other documents link to it. The two repository skills route tasks to these owners.
