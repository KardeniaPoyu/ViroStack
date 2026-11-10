# Adding a module (or a module parameter)

Read this when: you add a new module, or add, remove or change a key or default value in any
`config/modules/*.yaml` template. Both change the defaults contract.

You need: a clear statement of the method (tool, inputs, outputs, states) from the user or an
owner document; the conventions in [snakemake-rule-conventions](snakemake-rule-conventions.md);
the test patterns in [testing](testing.md). Use `NAME` for the new module name (lowercase, `_`).

Recent example to imitate: the commits that added `viral_diversity`
(`git log --oneline -- workflow/rules/diversity.smk`). Template registration and the contract
bump were one commit; the rule, script and tests were a second commit.

## Steps

1. Template. Create `config/modules/NAME.yaml`. Every setting the code reads is a key here,
   with its default and a comment that explains it. No other place holds defaults.

2. Register the module in `workflow/scripts/control/config.py`:
   - add `"NAME"` to `MODULES` (keep `"report"` last);
   - add it to `SAMPLE_MODULES` only if it cannot work without samples.

3. Root configuration and schema:
   - `config/config.yaml`: add `NAME: {enabled: false, config: modules/NAME.yaml}`. It must stay
     disabled (`.test/check_documentation.py` checks this).
   - `workflow/schemas/config.schema.yaml`: under `modules.properties` add `NAME: *id002`.

4. Defaults contract (required whenever any template changes). Compute the new hash:

   ```bash
   python -c "
   import sys, json, hashlib; sys.path.insert(0, 'workflow/scripts')
   from control.config import MODULES, read_yaml
   d = {m: read_yaml(f'config/modules/{m}.yaml') for m in MODULES}
   print(hashlib.sha256(json.dumps(d, sort_keys=True, separators=(',', ':')).encode()).hexdigest())"
   ```

   Then, with `N` = the current ID and `N+1` the new one:
   - `workflow/scripts/control/config.py`: set `DEFAULTS_CONTRACT_ID = N+1` and APPEND
     `N+1: "<new hash>"` to `HISTORICAL_DEFAULTS_HASHES`. Never change an existing ID's hash.
   - `config/defaults_contract.json`: set `"id"` and `"semantic_sha256"` to the new values.
   - `workflow/schemas/config.schema.yaml`: `defaults_contract: const: N+1`.
   - Replace `defaults_contract: N` everywhere it is written:
     `grep -rlE "defaults_contract['\"]?: N" . --exclude-dir=.git` (tests, `config/config.yaml`,
     `config/README.md`, `examples/`, `workflow/scripts/control/errors.py`).
   - Add a `CHANGELOG.md` line: "Defaults contract N+1: ...". Old configurations need the
     matching earlier release or `migrate`.

5. Rule file. Create `workflow/rules/NAME.smk` (or extend the related file), with everything under
   `if CTX.enabled('NAME'):` and its final outputs appended to `CTX.targets`. If it is a new
   file, add its stem to the `for rule_file in (...)` list in `workflow/Snakefile`, before `"report"`.

6. Script. Put it in `workflow/scripts/<area>/<script>.py`. Use the shared helpers in
   `workflow/scripts/lib/`: `lib.tables` (`read_tsv`, `write_tsv`), `lib.fasta`
   (`read_fasta`, `sequence_lengths`, `n50`), `lib.states` (`write_status` and the public states).
   Import them with `sys.path.insert(0, str(Path(__file__).resolve().parents[1]))`.
   Write `status.json` with a public state from `lib.states`. Missing upstream files are errors;
   a genuine empty result has its own state; never write an empty file to hide a failure.

7. Environment. Reuse an existing `workflow/envs/*.yaml` when it has the tool. A new environment
   needs pinned versions and is an environment change to report; see
   [environment specs](../../../workflow/envs/README.md).

8. Databases. Use `CTX.db('id')`; the ID must exist in `resources/databases/registry.yaml` with
   acquisition notes in [resource acquisition](../../../docs/usage/resource-acquisition.md).

9. Error codes. Rule-level checks raise `ValueError`/`ConfigError` with a clear message; they do
   not need a code. Only new errors in `workflow/scripts/control/*.py` or `scripts/pipeline.py`
   need a code in `workflow/scripts/control/errors.py`. After adding one, run
   `python scripts/generate_error_docs.py` (rewrites `docs/usage/errors.md`).

10. Reuse (only if later runs may reuse its products through `extend`): add an entry to
    `config/reuse.yaml` following the comments at its top, and test it in `tests/test_extend.py`.

11. Regenerate the module map and check it lists the new files:

    ```bash
    python scripts/module_map.py
    ```

12. Tests: add `tests/test_NAME.py` with script unit tests on hand-computed fixtures and a DAG
    dry-run test (pattern in [testing](testing.md)). Add the new clean rule file, script and test
    to `CLEAN` in `tests/test_style_ratchet.py`.

13. Documentation (owners, not skills):
    - `docs/modules/README.md`: a table row and a paragraph (inputs, outputs, states, boundary).
    - `docs/usage/outputs.md`: where the user finds the new files, if users read them.
    - `docs/development/evidence.md`: a row, normally `<=L2` with the next gate (a test requires it).
    - `CHANGELOG.md`: what was added and any method difference from a source script.

14. Run the full suite and `python .test/check_documentation.py`. Report the contract bump as an
    interface change.

## Adding one parameter to an existing module

Do steps 1 (edit the template), 4 (contract bump), the code change, tests, and the
`docs/modules/README.md` note. Read the value with `settings['key']`, never `.get`.

## If you see

- `CFG002` after editing a template: the contract was not bumped, or a hash does not match. Redo step 4.
- `CFG014` unknown module: the name is missing from `MODULES`, or misspelled in the rule guard.
- `test_checked_in_map_is_current` fails: run `python scripts/module_map.py` and commit the result.
- `test_evidence_table_lists_every_module` fails: add the row in `docs/development/evidence.md`.
- `test_checked_in_docs_equal_generated` fails: run `python scripts/generate_error_docs.py`.
- The DAG dry-run shows your rule while the module is disabled: something is outside the guard.
