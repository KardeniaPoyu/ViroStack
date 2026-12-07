# Testing

Read this when: you write a test, run the suite, or must say what a change has been verified to do.

You need:
- A Python with the packages in `requirements-dev.txt` (pytest, PyYAML, jsonschema, numpy), plus
  ruff and snakefmt at the versions `.github/workflows/ci.yml` installs.
- Python 3.11 or newer with the Snakemake version `.github/workflows/ci.yml` pins on `PATH` (older Pythons cannot install it) ([environment specs](../../../workflow/envs/README.md) say which).
  DAG tests find it with `shutil.which("snakemake")` and SKIP when it is missing, so check the
  skip reasons.

Verification levels and the per-module record: [evidence](../../../docs/development/evidence.md).

## Run the checks

1. Before every commit, from the checkout root, with the controller's `bin` first on `PATH`:

   ```bash
   PATH=/path/to/controller/bin:$PATH python scripts/check.py
   ```

   It runs exactly what CI runs, in the same order: formatting (ruff, snakefmt), generated files
   (module map, error codes, status schema), documentation links, the test suite and the demo
   project. CI calls the same script on several Python and Snakemake versions, so a local pass is
   the CI result for your versions. Expected last line: `All checks passed.`
   The full run takes about 12 minutes on a laptop. Stale `__pycache__` can serve old code on a fast
   filesystem; delete it or set `PYTHONDONTWRITEBYTECODE=1` when a test seems to run old code.
2. While working: `python scripts/check.py --quick`, or one test file:
   `python -m pytest -q -p no:cacheprovider modules/viral_diversity/tests/test_viral_diversity.py`.

   Quick mode runs the static steps and then only the test files related to what changed since the
   merge-base with `origin/main` (`--base REF` for another point), uncommitted files included: a
   changed test runs itself, a changed code file runs the tests the module map ties to its module
   plus every test that mentions its file name. It prints the selected files and ends with
   `quick: N of M test files; run scripts/check.py without --quick before committing`. Use it between
   edits inside one module. It is not evidence for a commit, a pull request or a report: it skips
   the fingerprint, evidence-digest and demo steps and every test it did not select, and a relation
   the module map cannot see (a shared helper, a changed column another module reads) is only caught
   by the full run. A change to shared code (Snakefile, `common.smk`, `workflow/scripts/control/`,
   `scripts/pipeline.py`, `config/*.yaml`) or to a file nothing maps makes `--quick` run everything
   and say why. `--jobs N` (or `auto`) runs the tests in parallel when pytest-xdist is installed;
   without it the flag says so and the run stays serial.
3. A generated file is stale: run the script the failure names (for example
   `python scripts/module_map.py`) and commit the result.
4. Read the pytest summary line (`N passed, M skipped`). Compare with the count before your change.
5. If the owner approved a push, look at the CI run (`gh run list --limit 1`); a red CI is unfinished work.
   Read every `SKIPPED` reason (`-ra` is on by default). A new skip in your area means your test did
   not run; say so in the report.

## Test layers (cheapest first)

| Layer | What it shows | Example |
|---|---|---|
| Script unit tests | The computation on hand-computed inputs | `modules/viral_diversity/tests/test_viral_diversity.py::test_alpha_hand_computed` |
| Script end-to-end | CLI arguments, output files and `status.json` | `execute(...)` helpers that call the script with `subprocess` |
| Configuration | Context loading, schema, error codes | `tests/test_control_config.py`, `tests/test_error_contract.py` |
| DAG dry-run | Rules exist only when enabled, inputs come from the right producer | `dry_run(...)` in `modules/viral_diversity/tests/test_viral_diversity.py` |
| Contract/ratchet | Generated docs current, style kept | `tests/test_module_map.py`, `tests/test_style_ratchet.py`, `tests/test_skills.py` |
| Linux-only real execution | Real Snakemake jobs in a prepared Conda env | `tests/test_mag_delivery.py` (needs `VIROME_TEST_CONDA_PREFIX`) |

These layers reach L2 (L3 for the Linux-only test); a real tool on real data is a separate step.

## Write a DAG dry-run test

Copy the `dry_run` helper from `modules/viral_diversity/tests/test_viral_diversity.py` and adapt it:

1. Write tiny input files into `tmp_path` (FASTA, FASTQ, tables) and a `databases.yaml`
   (`{}` when no database is needed; for a database, a real directory path in `tmp_path`).
2. Write a configuration dict with `schema_version: 1`,
   `project.root = str(tmp_path)`, `run.directory: runs/a`, and only the modules under test enabled.
3. Call Snakemake directly (in tests this is correct):

   ```python
   [snakemake, "-s", str(ROOT / "workflow/Snakefile"), "--configfile", str(config),
    "--directory", str(tmp_path / "runs/a"),
    "--runtime-source-cache-path", str(tmp_path / "cache"),
    "--cores", "1", "--rerun-triggers", "mtime", "--dry-run", "--printshellcmds"]
   ```

   Skip with `pytest.skip("Snakemake is not installed")` when `shutil.which("snakemake")` is `None`.
4. Assert on `result.stdout`: `"rule NAME" in result.stdout` when enabled, absent when disabled,
   the expected input path inside the rule's block, and the expected shell arguments.
5. For invalid settings assert `returncode != 0` and that the message names the field.

Always include one test where the module is disabled (or its producer is disabled) to prove
nothing of it runs.

## Script tests

- Import the script module directly (`sys.path.insert(0, str(ROOT / "workflow/scripts"))`) for
  pure functions; call it with `subprocess` for the CLI.
- Use synthetic or explicitly redistributable data. Compute expected values by hand in the test.
- Cover: normal input, genuine empty result (its own state), missing input (error), invalid values
  (error), and zero versus missing values (`0` versus `NA`).
- Optional libraries: `pytest.importorskip("scipy")` for cross-checks only, never for the main test.

## Regression tests for fixes

The test must fail on the old code for the reported reason. Run it once before the fix and note
the failure. Matching an error message alone is not enough; assert the wrong value or file.

## Ratchet and generated files

- `tests/test_style_ratchet.py`: files in `CLEAN` must keep lines at most 110 characters, no `;`
  between Python statements, no `settings.get(`/`.setdefault(` defaults. Add new clean files; never remove one. A repo-wide test also rejects module-setting reads with in-code defaults in every rule and script (`control/` and `vendor/` excluded).
- `tests/test_module_map.py`: regenerate with `python scripts/module_map.py`.
- `tests/test_error_contract.py`: every control-plane error has a registered code; regenerate
  `docs/usage/errors.md` with `python scripts/generate_error_docs.py`.
- `tests/test_skills.py`: skill references exist and are linked, sizes stay small, and every
  `pipeline.py`/`manage.py` command in the skills uses a real subcommand and flag.

## Report

Give the command, the pass/skip counts, the skip reasons that matter, and the highest
[verification level](../../../docs/development/evidence.md#verification-levels) reached.
