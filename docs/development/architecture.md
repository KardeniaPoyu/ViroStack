# Architecture and responsibility

The single scientific DAG is `workflow/Snakefile` plus its rules. The control helpers load explicit project configuration, inspect inputs, fix execution identity, build code releases and collect private diagnostics. They do not implement a second scheduler.

Module inputs resolve to enabled producers or explicit external products. External inputs remain read-only and do not imitate internal successful outputs. Module rules append selected formal outputs to the aggregate target. Shared gene prediction and other necessary internal steps are implementation details with declared prerequisites, not additional experiment-stage permissions.

Each module owns its manifest, configuration and rules in `modules/NAME/`, alongside any module-specific scripts, hooks, environments and tests. The Snakefile includes files by the `rule_order` declared in module manifests and `*.rules.yaml` sidecars, then appends unranked contributed modules in name order. Sidecars cover shared rule files in `workflow/rules/` and additional rule files within a module.

Internal and contributed modules declare the same versioned products with `provides` and declare inputs with `requires`. The same manifest can declare exported files and reuse bindings. See the [module author guide](../../skills/virome-maintain/references/adding-a-module.md) for the layout and an example.

Code releases contain executable source and configuration/asset specifications, never reads, installed environments or database contents. Actual resource identity is recorded separately. Queued and running tasks reference the fixed release, including helper scripts; developer worktree changes must not leak into it.

Run identity distinguishes scientific inputs/settings/resources from permitted scheduling retries. Configuration and output protocols carry versions. Public interface changes come with tests of direct consumers and explicit migration semantics. Configuration has no hidden overlay hierarchy.

## Where information belongs

| Information | Owner |
|---|---|
| Editable parameters and defaults | module configuration |
| Versioned product contract and supplementary export files | `provides` and `deliver` in `modules/NAME/module.yaml` |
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
