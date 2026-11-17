# Design notes

Proposals for discussion; only section 1 is implemented. Names of commands are placeholders. Read
[roadmap](README.md) first for status and decisions, and the [work plan](work-plan.md) for the packages that
implement these notes. Statements about current code were checked on 2026-11-16 against `scripts/pipeline.py`
and `workflow/scripts/control/{release,identity,append,config,reuse,reuse_equiv}.py`.

## 1. Plan fingerprint

**Purpose.** Make refactoring safe by proving that the work to be executed is unchanged.

**Idea.** For a fixed set of configurations (all modules enabled, each module alone, external-input
variants), dump the job graph in a canonical form: rule, wildcards, inputs, outputs, parameters, the
command text, a content hash of every script used, the environment pin hash, resources. Store the
result as a baseline. After each refactoring step compare byte for byte: identical means the commands,
scripts, environments and inputs of the covered scenarios are identical (see Limits below); any difference
needs an explanation.

**Mechanics (from experiments).** Raw dry-run text is not stable (header, job ids, `reason:` lines,
`tmpdir`); after stripping those it was identical across hash seeds and directories, but rule order differs
between Snakemake versions, so sort jobs and compare within one version. Add the script content hashes and
environment pin hashes that the dry run does not show.

**Status (2026-11-16): implemented as a baseline, run by `scripts/check.py`.** `scripts/plan_fingerprint.py`
builds a two-sample fixture project and dry-runs 41 scenarios: every module alone; four combinations (the core
viral chain, two abundance variants, and all modules except `mag_collection`, which is an alternative source
of `mag_catalog`); `verified/viral_detection_dvf`, the DeepVirFinder-only configuration of the real-tool
record in [evidence](../evidence.md); and one scenario per recipe in `config/recipes`. The baseline is in
`tests/fingerprints/`.

```bash
python scripts/plan_fingerprint.py check      # also a step of scripts/check.py; exit 1 on a difference
python scripts/plan_fingerprint.py update     # only for an intended change; say why in the changelog
```

Per job the record holds rule, wildcards, inputs, outputs, logs, resources, the command and the job's
environments, read from the rule's `conda:` directive (a directive that picks the environment from a literal
dict by a wildcard, as `viral_caller` does, is resolved with the job's wildcard). Per scenario it adds the
hashes of the repository files the commands name and the helpers those scripts import, the environments the
workflow requested while parsing, and the hashes of every environment file and pin file used.

What was checked: two consecutive checks agree; a copy of the checkout at another path agrees; a changed script, resource value or
environment file is reported, while a comment in a rule file is not. In a copy of the checkout, an edit to
`virsorter2.yaml` or to `dvf.linux-64.pin.txt` and a rule moved to another environment were each reported;
before per-job environments, the `virsorter2.yaml` edit was not reported in `alone/viral_detection`.
Normalisation drops job ids, `reason:` lines, `tmpdir`, the checkout and project paths, the quotes Snakemake
adds only for non-ASCII or special paths, and an absolute interpreter path. The `report` rule builds its
command from `sys.executable`, so its command contains the interpreter path; a portable command would be an
improvement, left unchanged here. The first baseline was made on macOS arm64 with 9.23.1; all 41 records
were identical under 9.27.1, and the baseline is now kept under the pinned 9.27.1. It has not been compared on Linux (CI will run it there).

**Limits.** Identical records mean the same jobs, commands, named scripts with their imported helpers, and
environment files; they do not cover:

- branches no scenario selects (each module runs with its defaults plus the few parameters it needs; add a
  scenario when a configuration gains a real-tool record or a recipe);
- values a rule passes outside its command text. Today every rule is a `shell:` rule, so parameters appear
  in the command; a `script:` or `run:` rule would need its parameters recorded too;
- files a command reads at run time without naming them (environment variables, files sourced by shell or
  R scripts, imports the static helper search misses);
- database content (the fixture databases are placeholders; the run identity checks real receipts);
- the Snakemake version and the platform: compare within one version, and expect the HPC Linux controller to
  need its own check before relying on it there.

**Covers.** All modules, including those that have never run (DAG construction is testable).
**Does not cover.** Nondeterministic tool output, and behaviour on real data for modules without a
real-tool record. Add a second layer: run the synthetic fixtures with real tools and compare product
checksums where the tools are deterministic.

## 2. Project lock and dispatch

**Problem (confirmed in the code).** When the checkout has no `release.json`, `scripts/pipeline.py:590-594`
freezes whatever is checked out. A new run of an old configuration, `plan` (`:570`, which dry-runs the
checkout directly), `check` and `extend` therefore use the code pulled last. `resume` is already protected:
the run identity includes a digest of every execution file (`identity.py:240-244`), so a changed checkout is
refused with `IDN002` inside Snakemake's `onstart`, after a new release directory has already been written.

Defaults are only partly exposed. A plain `init` copies every module template into the project
(`pipeline.py:188-193`), so values of existing keys stay; a key added upstream takes the new default, a key
removed or renamed upstream fails with `CFG005` (`config.py:181`), and recipe projects, which set only a
few `parameters`, take every changed default.

The run identity's code digest covers all of `scripts/`, maintenance tools included, so committing a new
script there makes every in-progress run resume only through its frozen release.

**Goal.** Pulling upstream changes must not change how an existing project runs.

**Design.**

- A lock file in the project names the release (`release_id`), the git commit it was frozen from, and the
  Snakemake version. A release id is a content digest and `.workflow/` is git-ignored, so the commit is what
  lets another machine rebuild the release (`git archive`, `create_release`, compare the id). A lock is
  never written from a checkout with uncommitted changes.
- No expanded configuration in the lock: each attempt records `effective-config.json`, and running the
  locked release reproduces its defaults.
- `pipeline.py` dispatches before importing anything else: it finds the lock from `--config` and executes
  the locked release's own `pipeline.py` (frozen releases already work as entry points). The identity,
  reuse and Snakefile code are unchanged.
- `upgrade` shows the effective-configuration difference between the locked and the current release and the
  changed files grouped by module; the lock changes only when the user accepts.
- Breakage to handle: flags a locked release does not know (the error names the lock and `upgrade`), a
  Snakemake version different from the lock's (warn), skills read from the checkout instead of the locked
  release (the pointer skill reads the release; section 10), projects without a lock (notice, and
  `lock --from-run`).
- Third-party modules are locked by commit and vendored into the release.

Prior art: `snakedeploy deploy-workflow --tag` pins a workflow version into a project; toolchain pins and lock
files (pyenv, rustup, Nix flake locks). Package A1 in the [work plan](work-plan.md#a1-project-lock-and-dispatch-m-review-2-3-h).

## 3. Evidence bound to what executes

Today the evidence table is written by hand and a row stays true only as long as nobody changes the
code. On 2026-11-16 the files of the seven modules with real-tool rows (module-map closure plus pin files)
were unchanged since `f01a6ed`, the commit of HPC run 86599, but nothing checks it.

**First step (package A3).** Keep the hand-written table and add, for rows at L3 or above, the scenario that
reproduces the verified configuration and a digest of that module's jobs in it (commands, environments,
code and environment hashes). `scripts/check.py` recomputes the digests. A row whose digest no longer matches
either gets re-verified or says "verified at X; execution content changed since". Because the digest is over
content, moving files without changing what runs keeps it. The digests at `f01a6ed` can be computed from a
worktree of that commit.

The fixture scenario must match the verified configuration, not the module's defaults: `viral_detection`
was verified with DeepVirFinder only, which is why `verified/viral_detection_dvf` exists.

**Later, if the table grows.** Structured verification records written by the verification run (module,
digest, database receipts, input identities, checker result), a derived level, a generated `evidence.md`,
and entities, activities and agents mapped to a provenance crate ([section 7](#7-ro-crate-export)).

## 4. Release adoption flow

- `release diff A B`: files changed, grouped by module.
- Decide whether completed products would be considered outdated by combining Snakemake's dry-run
  reasons with our own content hashes of each module's scripts **and the helpers they import**, its
  environment and pin files, and its databases (the `extend` reuse comparison has done this since
  2026-11-16, including names the module map resolves from literal dicts and tool loops):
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
- Strangler migration: existing modules stay as they are; only new modules use the layout. Discovered
  modules must reach every place that lists modules today, not only the module list in
  `workflow/scripts/control/config.py`: `MODULES` is used in 19 files, and `config/stages.yaml`,
  `config/reuse.yaml`, `methods`, the evidence table and the module map list modules too. Abstract the
  interface only after three real modules exist.
- New in-repository modules are loaded with `include` of `modules/*/rules.smk`, so they use `CTX` like the
  existing 35. Snakemake's `module` (own namespace, plain-data `config`) is kept for third-party code that
  should be isolated: every existing rule reads `CTX`, so none can move into a `module` block without a
  rewrite.
- Contributed modules start as experimental; promotion needs a verification record.
- **Status (2026-11-16):** discovery by `include` is implemented (`workflow/scripts/control/modules.py`):
  `modules/<name>/` with `module.yaml`, `config.yaml`, `rules.smk` and `skill.md` reaches the module
  list, defaults, stages, the Snakefile, the module map and frozen releases; `scripts/module_conformance.py`
  is in `check.py`; `examples/modules/contig_stats/` is a worked example (not shipped as a module). Not yet
  generated from module directories: the README module table, the evidence page, the reuse table, the
  database guide; database recipes and claims inside module directories are not read yet.
- Experiments 1 and 3 support discovery: a loop over `modules/*/Snakefile` loads new directories with no
  core change, and `pathvars` and `prefix` place results without hard-coded paths. A Snakemake `module`
  must receive **plain data** through `config` (paths, parameters, flags): a Python object such as `CTX`
  broke `script:` rules. `rule all` needs `default_target: True` because module rules load first.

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

Only rules whose command exists are shipped; the rows above that name `release diff`, the run crate or
unit-test generation wait for those features.

Output channels: `status` already has a schema'd `next` object (the single safe step); suggestions are a
separate `suggestions` list in that schema (rule, command, why, read-only flag), printed as `SUGGEST:`
lines after `NEXT:`. `check` writes JSON to stdout and `plan` writes Snakemake's output to stdout, so their
suggestions go into the JSON and to stderr. At most two per report; none when `next` says stop or ask the
user; one test per rule.

Skill rule: relay every `SUGGEST:` line to the user as a question; read-only `pipeline.py` subcommands may be
run directly, everything else is asked first. Snakemake commands against a run directory (for example
`--list-changes`) are not auto-run until their lock behaviour on an active run is tested.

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

**Status (2026-11-16):** `pipeline.py crate --run RUN` writes `ro-crate-metadata.json` from the records
below (workflow release, attempts as `CreateAction`, products with SHA-256, packages, database receipts).
Since 2026-11-18 a crate of the test fixture passes the required checks of `rocrate-validator` 0.14.0
(profiles RO-Crate 1.1, Workflow RO-Crate 1.0, Process Run Crate 0.5, Workflow Run Crate 0.5); no crate of
a real run has been checked.

Rules:

- Pure addition: a reader of existing provenance, no change to running code.
- Raw reads are referenced by accession and checksum, not copied.
- A Snakemake reporter exists: `snakemake-report-plugin-rocrate` (v0.1.0, 2026-11-05) writes a Provenance
  Run Crate and reads installed package versions from `conda-meta`
  ([prior art](prior-art.md#32-snakemake-report-plugin-rocrate)). The earlier note about `wrroc` and about
  Snakemake lacking tool versions was out of date: `wrroc` is a scaffold how-to, not a reporter. Whether to
  use the plugin and add ViroStack records (frozen release identity, database receipts, the reuse record),
  or to map our records to the profile ourselves, is **open**. Decide after a trial run shows what the plugin
  records and misses; the plugin is young, so do not make it a hard dependency before then.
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

**Status (2026-11-16):** `audit` (five checks), `sensitivity` plus `compare` (variant configuration, reuse
through `extend`, headline comparison) and `claims --text` (phrases stronger than a claim, unknown claim
citations) exist, with `config/claims/viral_catalog.yaml` and `viral_abundance.yaml`. All are tested on
hand-made tables only; none has been used on a real run.

## 10. Plugin packaging

Goal: install and update the agent-facing layer with one command per harness without making it depend
on any one harness.

Official documentation read on 2026-11-16 (pages are undated; re-read before building):

- **Claude Code** ([plugins reference](https://code.claude.com/docs/en/plugins-reference),
  [marketplace reference](https://code.claude.com/docs/en/plugins/marketplace-reference)). Manifest
  `.claude-plugin/plugin.json` is optional and only `name` is required; components at the plugin root:
  `skills/`, `commands/` (skills preferred), `agents/`, `hooks/hooks.json`, `.mcp.json`, `.lsp.json`,
  `output-styles/`, `themes/`, `monitors/`, `bin/` (added to `PATH`). A `CLAUDE.md` in the plugin is not
  loaded. Components are namespaced `plugin:name`. Hooks include `SessionStart`; `${CLAUDE_PLUGIN_ROOT}`
  points at the installed version. Marketplace `.claude-plugin/marketplace.json` needs `name`, `owner`,
  `plugins`; plugin sources can be relative paths, GitHub, git URLs, git subdirectories, npm or archives,
  pinned by `ref` or `sha`. `claude plugin validate [--strict]` checks both.
- **Codex** ([build plugins](https://developers.openai.com/codex/plugins/build/), now served from
  learn.chatgpt.com). A root `plugin.json` declaring the Agent Plugins schema
  (`agent-plugins.org/schemas/1.0.0`) is the primary manifest; `.codex-plugin/plugin.json` is a
  compatibility fallback. Plugins bundle `skills/`, an MCP configuration and assets; lifecycle hooks only in
  manually installed desktop plugins, run after the user trusts them, and such plugins are not eligible for
  the public directory. Marketplaces: `$REPO_ROOT/.agents/plugins/marketplace.json`,
  `~/.agents/plugins/marketplace.json` (the desktop app also reads `.claude-plugin/marketplace.json`);
  entries need `policy` and `category`; `codex plugin marketplace add owner/repo --ref REF`. Skills are read
  from `.agents/skills` (working directory and repository), `~/.agents/skills` and `/etc/codex/skills`;
  `~/.codex/skills` is not documented. The documentation does not say whether a plugin contributes
  `AGENTS.md` text.
- **DeepSeek Harness** ([repository](https://github.com/deepseek-ai/deepseek-harness)). MIT, built on Cordis,
  in developer preview with breaking changes announced; releases seen were 0.2.1-rc.1 (17 October) to
  0.2.2-rc.3 (13 November 2026), all pre-releases; the earlier note of a 2026-08-13 release was not
  confirmed. Plugins are npm-style TypeScript packages exporting `apply(ctx)` with a `dsh` field, installed
  from a registry, git or local paths (`dsh plugin --profile P <pnpm arguments>`); Node.js 24.9 or later.
  It reads global and project `AGENTS.md`. Skill loading is mentioned in release notes, but no format or
  directory was documented in the pages read; there is no hook manifest (the nearest event is
  `session/created`).
- The `SKILL.md` format (`name` and `description` in the frontmatter) follows the open Agent Skills standard
  (agentskills.io), which Claude Code and Codex both read.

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
- Status (2026-11-16): D6 deferred plugins, then the owner asked for every planned package to be finished,
  so a thin plugin exists in `plugins/virostack/` (not advertised in README): two pointer skills that read
  the real skills from the project's locked release, a Claude Code manifest and repository marketplace
  (`.claude-plugin/marketplace.json`; `claude plugin validate` passes with warnings for the missing author
  and icon) and a Codex root `plugin.json` with the Agent Plugins schema (not validated: Codex has no
  validator and installing would change the user's Codex configuration; no Codex marketplace file, its
  `policy` fields were not confirmed). DeepSeek Harness relies on `AGENTS.md`, which it reads; its plugin
  format is a TypeScript package in a pre-release product.
- A marketplace entry per harness in the same repository gives discoverability.

Verification: experiment 6, a minimal plugin in each harness that loads the pointer skill and runs the
session-start check, then the agent task suite through that install path.

## 11. Risks

- Scope: every added feature adds verification work. The thesis and paper take priority over layers 2
  and 3; layer 1 directly serves the reproducibility package.
- Experimental Snakemake features (caching) and unverified behaviours (see the features page) must not
  become load-bearing before their experiments pass.
- Opinionated layout can alienate users; keep the escape hatches and say so in the documentation.
- A claim of novelty needs the survey's support. The survey ([prior art](prior-art.md), package F3, about 30
  sources, absence not proven) covers `snakedeploy`, nf-core (templates, modules, lint), Workflow Run
  RO-Crate exporters (including the Snakemake `rocrate` reporter), virome pipelines (VirMake, ViWrap, What
  the Phage, Hecatomb and others) and agent-operable workflows. Neighbours it added: CSCCD-MetagenomeFlow
  (Snakemake with MCP and skill cards, includes a virome pipeline), Clew (run lineage and evidence), and
  Galaxy's MCP server. "Agent friendly" and "keeps evidence" are therefore not unique selling points; use
  the wording in its claims table and avoid its list of words.
- Licences are wider than DeepVirFinder: `workflow/scripts/vendor/` also holds CheckV ANI helpers (their
  README says redistribution permission needs review) and FAPROTAX `collapse_table.py` (BSD-style, notice
  required); `LICENSE` says clearance is pending; some registry resources (for example KEGG through DRAM-v)
  carry their own terms (package F1).
- One maintainer: every package adds to `check.py` time (about six minutes) and to review time.
