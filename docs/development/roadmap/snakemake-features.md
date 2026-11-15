# Snakemake features: what to adopt

Source: Snakemake 9.27.1 documentation (latest release on the change log page is 9.27.1, 2026-10-21,
bug fixes only; the newest feature release is 9.27.0). The repository pins Snakemake 9.23.1
(`workflow/envs/controller.yaml`). Some details came from a summarised copy of a page rather than the
page itself; those are listed under [not verified](#not-verified). Adoption criterion: **a feature is
adopted when it deletes code we maintain, or closes a known class of bug.** Using a feature only
because it is new is not a goal.

## Current use

Static text search over `workflow/Snakefile`, `workflow/rules`, `workflow/DatabaseSnakefile`,
`scripts` and `profiles` on 2026-11-15:

| Used | Not present |
|---|---|
| `conda:` (122 matches), `resources:` (89), pin files | `wrapper:`, `use rule`, `cache:`, `checkpoint`, `benchmark:`, `localrules`, `group`, `storage`, `pathvars`, `report()` |

Features reached only through the command line (for example `--retries`, `--list-changes`) are
documented in `skills/virome-use/references/snakemake-native.md`.

## Adoption table

Class: **A** adopt first, **B** adopt for new modules or after an experiment, **C** evaluate later,
**D** do not use.

| Feature | What it does (version) | Use here | Class |
|---|---|---|---|
| `--list-changes code/params/input`, `--rerun-triggers` | Snakemake records code, parameters and inputs per output and can list outdated outputs | Basis of "which products does this code change affect" for the release adoption flow, replacing a hand-written comparison | A (needs experiment 2) |
| `ensure()` | Declares output properties: non-empty, md5/sha1/sha256 (checksums from 9.4) | Enforces the rule that outputs come from running the tool, in the engine | A |
| `--generate-unit-tests` | One representative job per rule becomes a pytest in `.tests/unit` (per-test compare command 9.17, diffs 9.27) | Regression tests built from real runs; see [risk record](#risk-record) | A |
| `benchmark:` | Runtime and memory per job | Feeds the open "memory sizing" gates in the evidence table; default in new modules | B |
| `localrules`, `group`, `retries` | Run tiny jobs on the controller; bundle small jobs; retry failures | Fewer queue submissions on Slurm; `retries` already works through the command line | B |
| Dynamic `module` (9.0), `pathvars` (9.12), remote Snakefile shorthand (9.23) | Load modules in a Python loop; configure path parts per workflow, module or rule; pull a module by tag or commit | The official plugin mechanism; see the two cautions below | B, new modules only |
| `snakedeploy update-conda-envs --pin-envs` | Updates environment files and regenerates pin files | Maintenance helper; every bump is a method change and goes in the changelog | B |
| `checkpoint` | Re-evaluates the job graph when the number of outputs is unknown until run time | Possibly needed where binning produces an unknown number of bins; not checked in the code | to check |
| Official wrappers | Versioned wrappers, mostly for generic tools (bwa, diamond, samtools, fastp) | No wrappers found for the viral tools; none found for megahit or checkv (not exhaustive). Do not convert verified rules | C |
| `cache: True`, `--cache` | Cross-workflow result reuse keyed by rule, parameters, environment and input chain | Marked experimental; all parameters must go through `params:`; cache directory is world readable and writable. Does not replace `extend` | C |
| `--archive`, `--containerize` | Tarball of code, inputs and packages (platform specific); Dockerfile or apptainer definition | Complements the RO-Crate export for small examples, not for full datasets | C |
| `report()`, `--report` | HTML report with run statistics | The documentation does not say which software versions or parameters are recorded; our own provenance is richer | D |

### Two cautions

1. **A module has its own namespace.** Python variables and functions of the outer workflow are not
   visible inside it; data goes in through `config`. Existing rules rely on the global `CTX` object, so
   existing modules cannot simply be moved into `module` blocks. New modules can use `include`
   (shares `CTX`) or `module` (isolation, useful for third-party code; how `CTX` is passed must be
   tested).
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

## README Highlights requirement

Each feature above that is adopted **and verified** must appear in the README Highlights in the same
change, with a link to where it is verified. Do not add a feature to Highlights before that.
