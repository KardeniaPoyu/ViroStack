# Adding a module (or a module parameter)

Read this when: you add a new module, move code into a module's directory, or add, remove or change a key
or default value in a module template. Both change the defaults new runs get.

You need: a clear statement of the method (tool, inputs, outputs, states) from the user or an owner
document; the conventions in [snakemake-rule-conventions](snakemake-rule-conventions.md); the checks in
[verification-toolbox](verification-toolbox.md); the test patterns in [testing](testing.md). Use `NAME` for
the module name (lowercase, `_`).

## Where a module lives

Every module is a directory `modules/NAME/` (rules of `workflow/scripts/control/modules.py`):

| File | Holds | Required |
|---|---|---|
| `module.yaml` | `name`, `stage` (one of the stage declarations in module manifests), `summary`, `methods` (one sentence for the methods draft), `evidence: {level, record, next_gate}` | yes (a built-in module holds only `name`, optionally `stage`) |
| `config.yaml` | Parameter template: every setting the code reads, with its default and a comment | yes |
| `rules.smk` | Rules under `if CTX.enabled("NAME"):` | yes |
| `skill.md` | What an assistant needs to know to use the module | yes for an added module |
| `envs/NAME.yaml` + `envs/NAME.PLATFORM.pin.txt` | The module's own Conda environments (`CTX.env("NAME")`); names are unique across the repository | no |
| `scripts/` | Its scripts, named by a literal path (`str(REPO / "modules/NAME/scripts/x.py")`) | no |
| `claims.yaml` | What its products may and may not be taken to mean (ids start with `NAME.`) | no |
| `databases.yaml` | Preparation recipes in the format of `resources/databases/registry.yaml` | no |
| `smoke.yaml` | Smoke commands for its own environments | no |
| `tests/test_NAME*.py` | Its tests, collected by `pytest` | no |

The 35 built-in modules all live in `modules/` (moved in 2026-11); their parameter templates stay in
`modules/NAME/config.yaml`, their stage in the stage declarations in module manifests, their methods sentence in
`workflow/scripts/control/methods.py` and their level in the evidence table. That methods paragraph restates
the thresholds and choices of the module's rules and scripts, so a method change updates it and its test in
`tests/test_methods.py` in the same change. `workflow/rules/` keeps only shared code. Two worked examples: `examples/modules/contig_stats/` (claims, tests) and
`examples/modules/contig_gc/` (a step that may run in chunks).

## Add a new module

1. Copy `examples/modules/contig_stats/` to `modules/NAME/` and rename everything. Nothing in the core
   needs editing: discovery adds it after the built-in modules (`control.config.MODULES`).
2. `config.yaml`: every setting with its default; code reads `settings["key"]`, never `.get`. A slow step
   that may be split: `chunks: {STEP: 1}` ([chunking](chunking.md)).
3. `rules.smk`: everything under the guard; every rule has `log:`, `benchmark:` (the log path with
   `.benchmark.tsv`) and a pinned `conda:` environment; every output in `ensure()` (`directory()` outputs
   are exempt), with `non_empty=True` only where a correct run can never leave the file empty; output, log
   and benchmark paths from `CTX.result`, `CTX.work`, `CTX.log`; final outputs appended to `CTX.targets`.
4. Scripts: shared helpers in `workflow/scripts/lib/` (`lib.tables`, `lib.fasta`, `lib.states`,
   `lib.chunks`). Write `status.json` with a public state; a genuine empty result has its own state;
   never write an empty file to hide a failure.
5. Environment: reuse one in `workflow/envs/` when it has the tool; otherwise add `envs/` with pins.
6. Databases: `CTX.db("id")`; a new resource goes in `databases.yaml` of the module.
7. `module.yaml` with `evidence.level: <=L2` until a real run promotes it; `claims.yaml` for any product
   a reader could over-interpret.
8. Tests in `modules/NAME/tests/test_NAME*.py`: script unit tests on hand-computed fixtures, a DAG dry-run
   with the module on and off, and `equal_when_split` for a chunked step.
9. `python scripts/module_conformance.py`, `python scripts/module_map.py`, then `python scripts/check.py`.
10. `CHANGELOG.md`: what was added, and any method difference from a source script.

## Registering a module error

Declare module-specific errors in `module.yaml`. Each entry has a globally unique `code` of three
uppercase letters followed by three digits, a one-line `title` and a one-line `next_step`.
The CLI substitutes the known paths for `CONFIG` and `RUN` in the next step.

```yaml
errors:
  - code: XYZ001
    title: An expected table is missing
    next_step: Check the path in CONFIG, then rerun the command.
```

New codes are appended in module and declaration order. An optional `after` code places an entry
after an existing code when migrating its documentation. Regenerate the error docs with
`python scripts/generate_error_docs.py`.

## Move existing code into a module directory

A move is a refactor: no other edit in the same commit, proven unchanged.

1. A whole rule file: `git mv workflow/rules/FILE.smk modules/NAME/rules.smk`, add `module.yaml` with
   `name`, rename the `RULE_FILES` entry in `workflow/Snakefile` to `NAME` (it is included at the same
   place). Check: `python scripts/rule_text.py check` (byte-identical).
2. A block of a shared file: cut the module's block, starting at its guard, into `modules/NAME/rules.smk`
   behind a verbatim copy of the file's docstring and imports; take the first block and list `NAME` before
   the file in `RULE_FILES`, or take the last block and list it right after, so the definition order is
   kept. Check: `python scripts/rule_text.py check --ignore-headers`. Code that several modules read stays
   in the shared file.
3. Then `python scripts/plan_fingerprint.py check` (every scenario identical) and the targeted tests.
   Finished runs stay reusable: reuse compares a module's own rule blocks wherever they live.

## Adding one parameter to an existing module

Edit the template, add a `CHANGELOG.md` line naming the new default (a method change unless it only splits
work: then it belongs under `chunks:` or in `config/operational_parameters.yaml`), change the code, add
tests, and note it in `docs/modules/README.md`. Read the value with `settings["key"]`.

## If you see

- `CFG002`: a built-in template is missing at `modules/NAME/config.yaml`.
- `CFG014` unknown module: misspelled in the guard, or the directory has no `module.yaml`.
- `CFG017`: a built-in module's rules are in both `workflow/rules/` and `modules/NAME/`, or in neither.
- `ENV004`: an environment name is defined twice, or a module used `controller` or `smoke`.
- A conformance line naming `ensure()`, `benchmark:` or `CTX.result`: fix the rule as step 3 says.
- `test_checked_in_map_is_current` fails: run `python scripts/module_map.py` and commit the result.
- The DAG dry-run shows your rule while the module is disabled: something is outside the guard.

## Worked example

`examples/modules/fixture_observations/` reads an existing table and declares a
`votu_features@1` product. The module manifest declares its input, columns, methods
and supplementary deliverable. Its rule binds the files to one entry in `scripts/`.
Place the configuration template beside the manifest and keep environments, database
recipes and tests with the module.

Freeze the example with `release --module-dir` and plan it with the module enabled.
The example test follows the product through `result_summary`, `methods`, `export`
and `extend`.
