# Design notes

Proposals for discussion; none of this is implemented. Names of commands are placeholders. Read
[roadmap](README.md) first for status and decisions. Statements about current code are from reading
`workflow/scripts/control/release.py`, the module map and the documentation; other control files were
not read in depth.

## 1. Plan fingerprint

**Purpose.** Make refactoring safe by proving that the work to be executed is unchanged.

**Idea.** For a fixed set of configurations (all modules enabled, each module alone, external-input
variants), dump the job graph in a canonical form: rule, wildcards, inputs, outputs, parameters, the
command text, a content hash of every script used, the environment pin hash, resources. Store the
result as a baseline. After each refactoring step compare byte for byte: identical means the commands,
scripts, environments and inputs are identical, so the results are; any difference needs an explanation.

**Mechanics (from experiments).** Raw dry-run text is not stable (header, job ids, `reason:` lines,
`tmpdir`); after stripping those it was identical across hash seeds and directories, but rule order differs
between Snakemake versions, so sort jobs and compare within one version. Add the script content hashes and
environment pin hashes that the dry run does not show.

**Covers.** All modules, including those that have never run (DAG construction is testable).
**Does not cover.** Nondeterministic tool output, and behaviour on real data for modules without a
real-tool record. Add a second layer: run the synthetic fixtures with real tools and compare product
checksums where the tools are deterministic.

## 2. Project lock and dispatch

**Problem.** A run is frozen into a release, and `resume` refuses a changed checkout (`IDN002`), so runs
in progress are safe. A new run of an old configuration, however, appears to freeze the code of
whatever is checked out (`scripts/pipeline.py` creates a release when the checkout has no
`release.json`), and defaults may have changed.

**Goal.** Pulling upstream changes must not change how an existing project runs.

**Proposal.**

- `init` writes a project lock: the release id and the configuration with all defaults expanded.
- `pipeline.py` reads the lock and dispatches to that release instead of the checkout.
- `upgrade` shows which defaults changed and which changes are method changes; the lock changes only
  when the user accepts.
- Third-party modules are locked by commit and vendored into the release.
- The entry point must stay backward compatible (or defer to the release's own copy).

Prior art for the pattern: toolchain pinning and lock files (pyenv, rustup, Nix flake locks).

## 3. Evidence bound to what executes

Today the evidence table is written by hand and a row stays true only as long as nobody changes the
code. Proposal:

- A verification run writes a structured record: module, the job fingerprint of the module at that time
  (commands, script content hashes, environment pins, parameters), database receipts, input identities,
  checker result.
- A module's displayed level is derived: the highest level with a passing record whose fingerprint still
  matches. Otherwise the table shows "verified at release X; execution content changed since".
- `evidence.md` becomes a generated page, as `module-map.md` and the module table already are.
- Because the fingerprint is about content, not location, moving files does not invalidate a record.
- Record entities, activities and agents so the same data maps to a provenance crate
  ([section 7](#7-ro-crate-export)).

## 4. Release adoption flow

- `release diff A B`: files changed, grouped by module.
- Decide whether completed products would be considered outdated by combining Snakemake's dry-run
  reasons with our own content hashes of each module's scripts **and the helpers they import**:
  experiment 2 showed that Snakemake's `code` trigger misses edits to imported helpers, and that
  `--list-changes params` over-reports.
- `resume --adopt-release B` is allowed only when the changed files affect nothing already completed;
  the adoption is recorded. Otherwise point to `extend`.
- Changes are classified as **fix** (crash, path, resource) or **method** (tool, version, threshold,
  database, identifier or column meaning). A module manifest lists the method-affecting parameters; a
  change declared as a fix that touches them is refused. Method changes require a changelog entry.

## 5. Module layout

A module is one directory:

```
modules/<name>/
  module.yaml    id, version, products it needs and provides, method-affecting parameters
  rules.smk  scripts/  config.yaml (defaults and schema)
  envs/          environment files and pin files
  db/            database recipes (source, checksum, install steps, receipt format)
  tests/         fixture and independent checker
  claims.yaml    what a result may and may not be taken to mean
  skill/         agent-facing fragment, loaded only when the module is enabled
  evidence.yaml  verification records owned by the module
```

- The core discovers modules and generates what is hand-maintained today: the README module table,
  module map, evidence page, skill index, database guide.
- Modules refer to **product types** (for example viral contigs), not to other modules by name, so an
  external input can stand in for a module.
- Environments and databases are shared registries referenced as `id@version`.
- Strangler migration: existing modules stay as they are; only new modules use the layout; the single
  core change is the module list in `workflow/scripts/control/config.py` becoming "existing list plus
  discovered modules". Abstract the interface only after three real modules exist.
- Contributed modules start as experimental; promotion needs a verification record.
- Experiments 1 and 3 support this layout: a loop over `modules/*/Snakefile` loads new directories with no
  core change, and `pathvars` and `prefix` place results without hard-coded paths. A module must receive
  **plain data** through `config` (paths, parameters, flags): a Python object such as `CTX` broke `script:`
  rules. `rule all` needs `default_target: True` because module rules load first.

## 6. Proactive suggestions and agent portability

**Tool-side suggestions.** `status`, `check` and `plan` print `SUGGEST:` next to `NEXT:`, generated
deterministically from the situation, so every harness and model sees them. Initial catalogue:

| Situation | Suggestion |
|---|---|
| Code changed since the run | Show what is outdated with `--list-changes`; offer `release diff` |
| Run finished | Export the run crate and software table |
| User wants to rerun everything | Offer `extend` to reuse unaffected products |
| Unexpected rerun | Explain with `--list-changes` |
| Long run about to start | Review `plan` and benchmark history for resource sizing |
| A fix was just made | Offer a regression test through unit-test generation |

Skill rule: relay every `SUGGEST:` line to the user as a question; read-only commands may be run
directly, state-changing ones are asked first.

**Portability.** `AGENTS.md` plus `skills/*/SKILL.md` as the only source; other harnesses get one-line
pointers. Skills state decision rules ("to do X use Y, never Z") with a tested example, not feature
descriptions. Templates and the conformance check carry the knowledge that prose cannot guarantee.
Defensive rule groups are ablated in acceptance (see roadmap).

## 7. RO-Crate export

RO-Crate is a folder with a machine-readable `ro-crate-metadata.json` describing its files. The Workflow
Run RO-Crate profile collection has three levels: Process Run Crate (one tool execution), Workflow Run
Crate (workflow plus run) and Provenance Run Crate (steps and intermediate products, planned versus
actual). The profile paper is Leo et al. 2024, PLoS ONE (arXiv 2312.07852); profile versions are cited
inconsistently across pages, so check the current one.

Mapping from what the repository already records: frozen release (the workflow), `provenance/run.json`
(run identity), environment pin files (software and versions), database receipts and product
checksums (inputs and outputs), attempt records and `status` (what happened).

Rules:

- Pure addition: a reader of existing provenance, no change to running code.
- Raw reads are referenced by accession and checksum, not copied.
- Existing Snakemake reporter plugins (for example `wrroc`) exist, but a workshop report found Snakemake's
  own metadata lacks tool versions; our records are richer, so write our own exporter. Maintenance
  status of those plugins was not confirmed.
- Validate against the official profile before relying on it.
- Deposit the crate with the release on Zenodo; `CITATION.cff` already exists.

## 8. Project skeleton and submission export

Goal: someone starting a virome project begins in a clean state and ends with something submittable.

- `init` and `adopt` create a standard layout, a `.gitignore` that keeps data and results out, a
  configuration under version control, and a recommended commit and tag convention (a tag per frozen
  release or run). `adopt` brings an existing messy folder under the layout using the existing intake
  tooling.
- Every convention has an escape hatch; native Snakemake keeps working.
- Export commands: software and database table with exact versions, a methods paragraph generated from
  the lock, a data-availability statement stub, supplementary tables, and deposit tables (representative
  sequences with metadata). Which metadata fields repositories require (for example MIUViG, MIxS) must be
  confirmed before implementation.

## 9. Auditable virome conclusions

1. **`audit`** (first). Domain checks over product tables; each prints a finding, its evidence and
   suggested wording. Candidates: non-viral (bacterial or plasmid-like) sequences in the vOTU set,
   prophage reads counted along with their hosts in total-DNA data, read proportion versus particle
   counts, unclassified fraction, replicate count. The existing `contamination_flags` module is the
   first building block; input-side validators per tool are a separate backlog item.
2. **`sensitivity`** (later). Vary one threshold (clustering identity, breadth cutoff, database
   version), reuse unaffected products through the reuse machinery, report whether headline results
   hold.
3. **Claim-bound reporting** (later). Report statements cite claim ids tied to products and audit
   findings; text stronger than the claim is flagged.

A `claims.yaml` per product type feeds all three and the agent skill. Results of `audit` belong in the
run crate.

## 10. Plugin packaging

Goal: install and update the agent-facing layer with one command per harness without making it depend
on any one harness.

What was found (secondary sources only; formats changed during 2026, so read each official
documentation before building):

- Claude Code: `.claude-plugin/plugin.json`; `skills/`, `commands/`, `agents/`, `hooks/hooks.json` and
  `.mcp.json` at the plugin root; a marketplace file `.claude-plugin/marketplace.json`.
- Codex: a root `plugin.json` (the older `.codex-plugin/plugin.json` is still supported) bundling skills,
  MCP servers and hooks; a marketplace file `.agents/plugins/marketplace.json`. One source mentions a
  multi-vendor "Agent Plugins" standard, with conflicting dates. Plugins reportedly do not merge
  `AGENTS.md`.
- DeepSeek Harness (`dsh`): open source (MIT), built on the Cordis plugin framework, released
  2026-08-13 as a developer preview; plugins come from npm or GitHub; skills are pluggable.
- The `SKILL.md` format (`name` and `description` in the frontmatter) is read by many tools; install
  paths differ (`.claude/skills`, `.agents/skills`).

Design:

- The portable core stays in the repository: `AGENTS.md`, skills in the open format, `SUGGEST:` lines.
- A plugin is a **thin adapter** per harness: manifest, a pointer skill, optional hooks. The pointer skill
  carries no instructions of its own; it tells the agent to find the project lock and read the skills
  from the project's locked release. Reason: a globally installed plugin updates on its own schedule,
  while a project must keep the instructions that match its locked release
  ([project lock](#2-project-lock-and-dispatch)). `skills install` already writes pointer skills; plugins
  formalise their distribution and updates.
- Hooks are optional and minimal (for example, at session start run `skills status` and the lock check).
  Nothing may depend on a hook, because the harnesses differ.
- An MCP server exposing `status --json`, `plan` and `check` as typed tools is built only if acceptance
  shows the model failing at command-line use; otherwise it is one more server to maintain.
- Slash commands are convenience for Claude Code; skills are the portable unit.
- A marketplace entry per harness in the same repository gives discoverability.

Verification: experiment 6, a minimal plugin in each harness that loads the pointer skill and runs the
session-start check, then the agent task suite through that install path.

## 11. Risks

- Scope: every added feature adds verification work. The thesis and paper take priority over layers 2
  and 3; layer 1 directly serves the reproducibility package.
- Experimental Snakemake features (caching) and unverified behaviours (see the features page) must not
  become load-bearing before their experiments pass.
- Opinionated layout can alienate users; keep the escape hatches and say so in the documentation.
- A claim of novelty without a survey is a liability.
