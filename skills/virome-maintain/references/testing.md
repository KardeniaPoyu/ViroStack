# Testing

Read this when: you write a test, run the suite, or must say what a change has been verified to do.

You need:
- A Python with the packages in `requirements-dev.txt` (pytest, PyYAML, jsonschema, numpy).
- The controller's `snakemake` on `PATH`, at the pinned version
  ([environment specs](../../../workflow/envs/README.md)). DAG tests find it with
  `shutil.which("snakemake")` and SKIP when it is missing, so check the skip reasons.

Verification levels and the per-module record: [evidence](../../../docs/development/evidence.md).

## Run the suite

1. From the checkout root, with the controller's `bin` first on `PATH`:

   ```bash
   PATH=/path/to/controller/bin:$PATH python -m pytest -q -p no:cacheprovider
   ```

   `-p no:cacheprovider` keeps pytest from writing `.pytest_cache` into the checkout.
2. Run one file while working: `python -m pytest -q tests/test_viral_diversity.py`.
3. Also run the documentation check that CI runs:

   ```bash
   python .test/check_documentation.py
   ```

   Expected: `Module template coverage and local documentation links: OK`.
4. Read the summary line (`N passed, M skipped`). Compare with the count before your change.
   Read every `SKIPPED` reason (`-ra` is on by default). A new skip in your area means your test did
   not run; say so in the report.

## Test layers (cheapest first)

| Layer | What it shows | Example |
|---|---|---|
| Script unit tests | The computation on hand-computed inputs | `tests/test_viral_diversity.py::test_alpha_hand_computed` |
| Script end-to-end | CLI arguments, output files and `status.json` | `execute(...)` helpers that call the script with `subprocess` |
| Configuration | Context loading, schema, error codes | `tests/test_control_config.py`, `tests/test_error_contract.py` |
| DAG dry-run | Rules exist only when enabled, inputs come from the right producer | `dry_run(...)` in `tests/test_viral_diversity.py` |
| Contract/ratchet | Generated docs current, style kept | `tests/test_module_map.py`, `tests/test_style_ratchet.py`, `tests/test_skills.py` |
| Linux-only real execution | Real Snakemake jobs in a prepared Conda env | `tests/test_mag_delivery.py` (needs `VIROME_TEST_CONDA_PREFIX`) |

These layers reach L2 (L3 for the Linux-only test); a real tool on real data is a separate step.

## Write a DAG dry-run test

Copy the `dry_run` helper from `tests/test_viral_diversity.py` and adapt it:

1. Write tiny input files into `tmp_path` (FASTA, FASTQ, tables) and a `databases.yaml`
   (`{}` when no database is needed; for a database, a real directory path in `tmp_path`).
2. Write a configuration dict with `schema_version: 1`, the current `defaults_contract`,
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
