# Goal: take over any earlier workflow's results (approved 2026-12-21)

Follows [goal-generic-import.md](goal-generic-import.md). The owner set the project's niche on
2026-12-21: ViroStack is the workflow you can enter at any stage and keep extending, including from the
results of another workflow. Today `init --import-layout` binds a fixed set of eleven products (reads,
contigs, viral candidates, catalog, clusters, members, four abundance matrices) and reads completion
from one table row. Every other external input lives in a field of its own (`inputs.*`,
`crispr.import_arrays`, `result_summary` imports, MAG quality evidence and others), unknown to the
importer. This goal makes the importer generic: a layout binds any product that any module accepts.
The owner said "你应该处理代码框架" (handle the code framework); the decisions below are software-only
and recorded here as approved. The work goes through without per-step asks inside the limits below.

## Decisions (approved)

- T-D1 **Import points.** Every place where ViroStack accepts an externally produced file is an
  *import point*, declared once by the module that reads it, in its `module.yaml` under `imports:`: a
  name, scope (`sample` or `run`), kind (`fasta`, `table`, `directory`, `file`), the configuration field
  or samples-table column it binds, the key or required columns of its contract, and which reader checks
  it. Existing field names and their behaviour stay as they are; the declaration describes them. Shared
  rules outside `modules/` (samples-table columns, `inputs.*`) are declared in one registry file for the
  control layer.
- T-D2 **Layout schema 2.** A layout binds products to import points by name, at sample or run scope.
  Schema 1 files keep working unchanged: their eleven roles are import points of schema 2.
- T-D3 **Completion markers.** Besides the table-row marker: `files_exist` (listed files present and
  non-empty) and `nextflow_trace` (a trace file in which named processes have status `COMPLETED` for the
  expected sample count). A layout may combine markers; all must pass.
- T-D4 **Declarative converters.** A binding may name a converter from a closed set: column rename,
  delimiter, identifier rewrite by a regular expression (table column or FASTA header), select columns.
  No code in layouts. A converted product is written under `PROJECT/inputs/`, the source stays
  untouched, and the import record keeps source and output SHA-256 plus the converter spec. A rewrite
  that maps two identifiers to one, or leaves an identifier unmatched, is refused.
- T-D5 **Completeness.** For each stage, `replaces` stays explicit. `init` refuses when an enabled
  module downstream of a replaced module needs a product that no binding and no remaining producer
  supplies, and names the import point to bind.
- T-D6 **No hidden imports.** A test lists every configuration field and samples column that names a
  path and fails when one is not a declared import point. `module_conformance.py` checks `imports:`.
- T-D7 **Nothing workflow-specific in the repository** (as G-D4/G-D5): examples and tests use
  fictional workflows. Layouts for real pipelines are a later goal, tested on their real outputs.

## Tasks

- [x] K1 Inventory every external-input field and column (schema, module configs, rules, control code);
      write `docs/development/import-points.md`; add the T-D6 test (it may start with a known-gap list
      that K2 empties).
- [x] K2 Declare `imports:` in every module that has one, plus the control-layer registry; extend
      `module_conformance.py`; the known-gap list is empty.
- [x] K3 Layout schema 2 loader and `init` binding of any import point, at both scopes; every test in
      `tests/test_layout_import.py` passes unchanged; new tests with a fictional workflow that hands over
      a product outside the old eleven (for example a CRISPR array table and a MAG quality table).
- [x] K4 Markers (T-D3) with tests, including a failed process in a trace and a missing file.
- [x] K5 Converters (T-D4) with tests: rename, regex rewrite, refusal of collisions and unmatched ids,
      record hashes; source files unchanged (checked by hash before and after).
- [x] K6 Completeness check (T-D5) with a test that leaves a needed product unbound.
- [x] K7 Error codes in the existing families with `NEXT:` lines and generated docs; `import-layouts.md`
      schema-2 section; skill reference update; CHANGELOG under Unreleased (not a method change: no rule
      or tool behaviour changes).
- [ ] K8 Full `python scripts/check.py` passes; one report: what landed, test counts, what is not done.

## Limits

- Branch `takeover-framework`, cut from `main` at 6429515. `main` takes paper bug fixes only, so nothing
  is merged into `main` and nothing is pushed without the owner's word.
- No server access, downloads, job submission, deletion of results.
- No change to any module's rules, tools, parameters or outputs. If declaring an import point would need
  one, stop that item and list it in the report.

## Stop conditions

- A decision above turns out to conflict with existing behaviour that users rely on.
- `scripts/check.py` fails on `main` itself before any change (report, do not fix here).
