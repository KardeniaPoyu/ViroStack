# Snakemake features: what to adopt

Source: Snakemake 9.27.1 documentation (latest release on the change log page is 9.27.1, 2026-10-21,
bug fixes only; the newest feature release is 9.27.0). The repository pinned Snakemake 9.23.1
(`workflow/envs/controller.yaml`) until 2026-11-16 and pins 9.27.1 since. Some details came from a summarised copy of a page rather than the
page itself; those are listed under [not verified](#not-verified). Adoption criterion: **a feature is
adopted when it deletes code we maintain, or closes a known class of bug.** Using a feature only
because it is new is not a goal.

## Current use

Static text search over `workflow/Snakefile`, `workflow/rules`, `workflow/DatabaseSnakefile`,
`scripts` and `profiles` on 2026-11-15 (since then `benchmark:` was added: every rule in `modules/` and
`workflow/rules/` has one, 128 of 128 on 2026-12-01):

| Used | Not present |
|---|---|
| `conda:` (122 matches), `resources:` (89), pin files | `wrapper:`, `use rule`, `cache:`, `checkpoint`, `localrules`, `group`, `storage`, `pathvars`, `report()` |

Features reached only through the command line (for example `--retries`, `--list-changes`) are
documented in `skills/virome-use/references/snakemake-native.md`.

## Adoption table

Work packages for the class A and B rows: [work plan, next phase](work-plan.md#next-phase-snakemake-features-by-default-pillar-2).

Class: **A** adopt first, **B** adopt for new modules or after an experiment, **C** evaluate later,
**D** do not use.

| Feature | What it does (version) | Use here | Class |
|---|---|---|---|
| `--list-changes code/params/input`, `--rerun-triggers` | Snakemake records code, parameters and inputs per output and can list outdated outputs | Basis of "which products does this code change affect" for the release adoption flow, replacing a hand-written comparison | A, with limits ([results](#experiment-results-2026-11-15)) |
| `ensure()` | Declares output properties: non-empty, md5/sha1/sha256 (checksums from 9.4) | Enforces the rule that outputs come from running the tool, in the engine. Required for modules added as directories since S1; built-in modules get it at their next real run (S3) | A |
| `--generate-unit-tests` | One representative job per rule becomes a pytest in `.tests/unit` (per-test compare command 9.17, diffs 9.27) | Regression tests built from real runs; see [risk record](#risk-record) | A |
| `benchmark:` | Runtime and memory per job | Feeds the open "memory sizing" gates in the evidence table; on every rule since 2026-12-01 | in use |
| `localrules`, `group`, `retries` | Run tiny jobs on the controller; bundle small jobs; retry failures | Fewer queue submissions on Slurm; `retries` already works through the command line | B |
| Dynamic `module` (9.0), `pathvars` (9.12), remote Snakefile shorthand (9.23) | Load modules in a Python loop; configure path parts per workflow, module or rule; pull a module by tag or commit | `module` for isolated third-party code; new in-repository modules use `include` (they need `CTX`); see the two cautions below | B, third-party code only |
| `snakedeploy update-conda-envs --pin-envs` | Updates environment files and regenerates pin files | Maintenance helper; every bump is a method change and goes in the changelog | B |
| `checkpoint` | Re-evaluates the job graph when the number of outputs is unknown until run time | Not needed now: checked 2026-11-16 (S5), see [results](#s1-and-s5-2026-11-16). Revisit if a module ever needs one job per bin or per genome | not needed |
| Official wrappers | Versioned wrappers, mostly for generic tools (bwa, diamond, samtools, fastp) | No wrappers found for the viral tools; none found for megahit or checkv (not exhaustive). Do not convert verified rules | C |
| `cache: True`, `--cache` | Cross-workflow result reuse keyed by rule, parameters, environment and input chain | Marked experimental; all parameters must go through `params:`; cache directory is world readable and writable. Does not replace `extend` | C |
| `--archive`, `--containerize` | Tarball of code, inputs and packages (platform specific); Dockerfile or apptainer definition | Complements the RO-Crate export for small examples, not for full datasets | C |
| `report()`, `--report` | HTML report with run statistics | The documentation does not say which software versions or parameters are recorded; our own provenance is richer | D |

### Two cautions

1. **A module has its own namespace.** Python variables and functions of the outer workflow are not
   visible inside it; data goes in through `config`. Existing rules rely on the global `CTX` object, so
   existing modules cannot simply be moved into `module` blocks. Experiment 1 showed that a Python
   object passed through `config` breaks `script:` rules, so new in-repository modules use `include`
   (shares `CTX`) and `module` is kept for isolated third-party code that takes plain data.
2. **Remote modules conflict with frozen code.** A module can be pulled from GitHub by tag or commit,
   but a release must contain exactly the code that runs. At freeze time the source must be resolved to
   a commit and copied into the release; nothing is fetched at run time.

## Experiments before design

Run in a scratch directory with a toy Snakefile; none of them touches the repository.

1. Dynamic `module` in a loop: can `CTX` be passed through `config`? Does scanning a directory work
   (the documentation shows only a `for` loop)?
2. Edit a script file used by a rule (not a `shell:` string). Does `--list-changes code` report it?
3. `pathvars` with `prefix`: can it replace result paths built from the module name?
4. `--generate-unit-tests` on a toy workflow: quality of the output, behaviour with nondeterministic
   tools.
5. `cache: True` on a rule with several outputs.
6. Plugin packaging (not a Snakemake feature): a minimal plugin in Claude Code, Codex and DeepSeek
   Harness that loads a pointer skill and runs a session-start check
   ([design notes](design-notes.md#10-plugin-packaging)).

Also needed for the plan fingerprint: which dry-run output is stable enough to compare byte for byte
(`--dry-run -p`, `--detailed-summary`, `--dag`).

## Experiment results (2026-11-15)

Experiments 1-5 were run on toy workflows in a scratch directory, with the installed Snakemake 9.23.1
and an isolated 9.27.1. Results were identical on both versions except where stated. Experiment 6 (plugins)
has not been run. Toy workflows were not added to the repository; promote them to test fixtures when the
upgrade work starts.

**Experiment 2: `--list-changes` and rerun triggers.**

- `code` detects an edit to a `script:` file (even a comment), to a `shell:` string and to a `run:` block.
- `code` does **not** detect an edit to a helper module imported by a script: nothing was listed and the
  dry run said nothing to be done. ViroStack scripts import helpers, so Snakemake's trigger cannot be the
  only impact analysis; keep our own content hashes over each module's script and imported helpers (the
  module map already lists imported helpers).
- `--list-changes params` listed every output even when nothing had changed, so it is unreliable. The dry
  run's reason text was accurate ("Params have changed since last execution ... before 'x' now 'y'").
- `--list-changes input` listed nothing after an input file's content changed; the dry run reported
  "Updated input files" instead. Use dry-run reasons rather than `--list-changes params` and `input`.

**Plan fingerprint feasibility.** Raw `--dry-run -p` output differs between runs: header date, workflow id,
host, job ids, `reason:` lines (they list files in set order) and `resources: tmpdir=` (machine specific).
After removing the header, `jobid:`, `reason:` and `tmpdir` lines, the text was identical across four hash
seeds and across two directory paths (a 24-sample toy, 50 jobs). The order in which rules are listed differs
between 9.23.1 and 9.27.1, so a fingerprint must sort jobs and be compared within one Snakemake version.
Dry-run text contains no script content hash or environment pin hash; those must be added. The real
ViroStack plan is fingerprinted since 2026-11-16 ([design notes](design-notes.md#1-plan-fingerprint));
extraction through the Python API was not tried (text is enough while every rule is a `shell:` rule).

**Experiment 1: dynamic modules.**

- A loop that scans `modules/*/Snakefile` and loads each as a `module` works; adding a third module
  directory needed no change to the loop.
- Rules loaded from modules before `rule all` become the default target; `rule all` needs
  `default_target: True`.
- `use rule * from m as m*` joins the alias and rule name without a separator (`alphamake`).
- Passing a Python object (a stand-in for `CTX`) through the module's `config` worked for shell rules but a
  `script:` rule failed with an ImportError from `snakemake.workflow`; with only plain values in `config` the
  same script rule worked. The cause (serialisation of `config` for scripts) is inferred, not confirmed.
  Consequence: a module contract should pass plain data (paths, parameters, flags), not `CTX`; existing
  modules cannot simply move into `module` blocks.
- `{config[key]}` inside `shell:` failed ("name unknown"); read config into `params:` instead. Worth a line
  in the agent skill.

**Experiment 3: `pathvars` and `prefix`.** Both work on 9.23.1 and 9.27.1. `<results>`, `<logs>` and
`<benchmarks>` placeholders in a module's rules take their values from the workflow's `pathvars:`, which a
module block can override; `prefix:` moves a module's files under a directory. New modules can therefore
avoid hard-coded result paths. Not tested: config-level overrides and the flag for external inputs.

**Experiment 4: `--generate-unit-tests`.** It produced a `.tests/unit` tree with a test per rule, copied
inputs and expected outputs. Five of six toy tests passed (about 16 seconds); the rule with
nondeterministic output failed, as expected from byte comparison. The generated tests call `python -m
snakemake` from `PATH`, so the right Python must come first, and they assume a plain `Snakefile` plus a
config directory. Whether that works with ViroStack's `pipeline.py`-built configuration, and with conda
environments, is untested.

**Experiment 5: `cache: True`.** Works on both versions for a rule with named multiple outputs and
`SNAKEMAKE_OUTPUT_CACHE`: a second working directory reused the results. The outputs become **symlinks into
the shared cache directory** (the first run moves them there). That conflicts with product identity and
read-only products as ViroStack records them, so it stays class C.

**Upgrade readiness: 9.23.1 versus 9.27.1.** `scripts/check.py` was run in two isolated Python 3.11 virtual
environments that differ only in the Snakemake version. Both passed everything: formatting and generated
files, 958 tests passed and 6 skipped (about 6 minutes each), and the demo project's `check` and `plan`
(a dry run). So the local suite sees no difference between the two versions. This is a synthetic-level
result: it did not build conda environments, run real tools or submit to Slurm, so it does not replace
the real-tool runs in [evidence](../evidence.md). The plan was to rerun the HPC end-to-end test on 9.27.1
before moving the pin; on 2026-11-16 the owner moved the pin without that rerun (package B3), so the
real-tool records still stand for 9.23.1 only.

### S1 and S5 (2026-11-16)

**S1, `ensure()` and `pathvars` through `include`.** A toy workflow on 9.27.1 with a workflow-level
`pathvars:` block and a rules file brought in by `include`: `<results>` and `<logs>` resolved in the
included rules, and an output declared `ensure(..., non_empty=True)` that came out empty failed the job and
was removed. Both therefore work for modules added as directories. Decision: the conformance check requires
`ensure()` on every output (`directory()` outputs exempt) and output, log and benchmark paths from
`CTX.result`, `CTX.work` and `CTX.log`. `pathvars` is **not** adopted: `CTX` is already the one place that
decides result, work and log paths for the built-in modules, and a second mechanism would let new modules
lay out their files differently. The copied example module still plans with `ensure()` (dry run in
`tests/test_module_discovery.py`). Real-tool behaviour of `ensure()` is not checked.

**S5, `checkpoint`.** Every step whose number of products is unknown before it runs writes a `directory()`
and the next tool reads the whole directory: binning and DAS Tool (`mag.smk`), CheckM2, GUNC, selection,
dRep and the MAG collection; marker-tree families come from the configuration (`trees.smk`). No rule fans
out per bin or per genome and nothing works around a missing per-item job, so a checkpoint would remove no
workaround. Cost of the current shape: per-bin work runs inside one multi-threaded job rather than as
separate cluster jobs; no measurement says that matters. Static reading of the rules only.

## Risk record

Unit-test generation, recorded rather than blocked:

- Output comparison is byte for byte by default; nondeterministic or multithreaded tools need a custom
  comparison command.
- Tests copy real inputs into `.tests/unit`: keep inputs small and never include private data.
- Intermediate files must be kept (`--notemp`) for the tests to be useful.
- Generated tests add files to the repository; decide where they live and what is committed.

## Not verified

- A custom wrapper repository prefix (`--wrapper-prefix` or similar) is not documented on the page
  read; only `file:` paths and full URLs are.
- Whether wrapper environments can be pinned to exact package versions as ours are.
- Storage plugins (http, zenodo), `handover`, and wrapper `meta.yaml` and test layout were not read.
- `--list-conda-envs` and the report plugin interface were seen only in the command synopsis.
- Whether directory scanning, or `module` under an `if`, is supported (inferred from the loop example).

## Where to document adopted features

Update the relevant usage guide and link to the verification record in the same change.
Keep README Highlights short. Include an upstream feature there only if it changes how
a researcher chooses a starting point, interprets results or continues a study.
