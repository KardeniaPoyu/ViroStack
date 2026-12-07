# Snakemake features in use, and where

Read this when: you are about to implement something that sounds like scheduling, splitting, retrying,
timing, checking outputs or packaging; Snakemake (or this repository) probably does it already. Also when a
user asks whether ViroStack supports a Snakemake feature.

You need: the rule file you are changing and [snakemake-rule-conventions](snakemake-rule-conventions.md).
User-facing commands for the same features: [snakemake-native](../../virome-use/references/snakemake-native.md).
The survey behind this table, with tested versions: [roadmap](../../../docs/development/roadmap/snakemake-features.md).

## In use

| Feature | What it does here | Where | Use it when |
|---|---|---|---|
| DAG from `input:`/`output:` | Snakemake links steps by file names; a step runs when its inputs exist | every rule | Always: never write a job loop, a polling service or a second scheduler |
| One cluster job per rule job | Each job (one sample, one chunk) is a separate Slurm job; independent jobs run on different nodes at once | `profiles/slurm`, `profiles/slurm-generic` | Multi-node parallelism needs no code |
| `resources:` (`mem_mb`, `runtime`) and `threads:` | Per-job requests; profiles override per rule with `set-resources` | rules, profiles | Every heavy rule |
| `sample_slots` resource | Caps how many per-sample jobs run at once | `profiles/*/config.yaml` | Protect the account's quota |
| `benchmark:` | Writes each job's run time, memory and CPU to a TSV next to its log | every rule (`.log` -> `.benchmark.tsv`) | Every new rule |
| `ensure(..., non_empty=True)` | Fails a job whose output is empty | added modules; built-in rules only after [the empty-output survey](../../../docs/development/empty-outputs.md) confirms a row | Outputs that a correct run never leaves empty |
| `scattergather:` with `scatter.`/`gather.` | Splits one step into N chunk jobs and merges them | [chunking](chunking.md), `examples/modules/contig_gc` | A slow per-record step; count from `chunks.STEP`, default 1 |
| `--until` and stage target rules | Stops a run after a phase | the stage declarations in module manifests, `pipeline.py run --stage NAME` | Wall-time limits, checking results between phases |
| `localrule: True` | Runs a tiny rule on the controller | e.g. `mag_effective_configuration` | Rules that write a small file in milliseconds |
| `--retries`, `--keep-going`, `--rerun-incomplete` | Retry flaky jobs, keep independent branches going, redo cut-off jobs | profile or after `--` (`--rerun-incomplete` always on) | Transient failures |
| Job groups (`--groups RULE=G --group-components G=N`) | Submits several small jobs as one cluster job | profile (`groups:`, `group-components:`), not set by default | Many jobs of seconds each; try in a pilot first (unverified here), it is not exercised by the test suite. Job arrays (`slurm-array-jobs`, `slurm-array-limit`; official Slurm plugin only, not `slurm-generic`) are the alternative for independent jobs of one rule; same caveat |
| `conda:` with pinned environments | Each rule's tools from a pinned environment | `workflow/envs/`, `modules/NAME/envs/` | Every rule that runs a tool |
| `shell.prefix` | Strict bash, thread caps, per-run `TMPDIR`, release checks | `workflow/Snakefile` | Never repeat these in a rule |
| `onstart`/`onsuccess`/`onerror` hooks | Writer guard, identity, attempt records | `workflow/Snakefile` | Do not bypass (`--no-hooks` is refused) |

## Deliberately not used

| Feature | Why not | Instead |
|---|---|---|
| `module` directive (`use rule ... from`) | Every module shares the `CTX` context (paths, identity, products, targets); separate namespaces would mean rewriting all modules and redoing their verification (owner, 2026-11-17: not before publication) | Rule files included by `rule_order`, followed by unranked contributed modules in name order |
| `pathvars` | A second place for paths next to `CTX.result`/`CTX.work`/`CTX.log` | The `CTX` helpers |
| `--set-scatter` | Would change chunk counts outside the recorded configuration | `chunks.STEP` in the project configuration (refused with `RUN008`) |
| Remote storage plugins, staging to node-local disk | Several rules hand a results directory to their script; it must be the directory the job writes to | A shared filesystem ([running](../../../docs/usage/running.md)) |
| `--touch`, `--forcerun`, `--delete-*`, `--nolock` and the others refused by `RUN008` | Rewrite or hide recorded results | The alternatives in `workflow/scripts/control/native.py` |
| Rule inheritance (`use rule X as Y with:`) | Not needed so far; it hides the full rule from the module map | Write the rule out |

## Before you add a feature

1. Search this table, [snakemake-native](../../virome-use/references/snakemake-native.md) and the
   [verification toolbox](verification-toolbox.md).
2. Prefer Snakemake's own mechanism over code in `workflow/scripts/control/`.
3. A new mechanism goes into this table, with where it is and when to use it, in the same change.
