# Changelog

## 0.1.0-dev — development candidate

- Establish a generic configuration-driven workflow with external project/run directories.
- Separate analysis code, shared resources, logs, provenance and private support cases.
- Add explicit reference preparation and read-only registration, generic local/Slurm profiles, and version-bound AI use/maintenance instructions.
- Require an explicit defaults contract for schema 1; unbound historical configurations are not interpreted automatically. Materialization writes a separate configuration, run and diff.
- Support optional MAG candidate assembly sequence-membership checks; absent assembly evidence remains unverified and does not prove historical sample origin.
- Require schema 2 full-directory resource receipts; register to a new receipt path, preserving existing databases and receipts.
- Pin CheckV and its called scientific dependencies to the identified source versions.
- Add a focused abundance rule-to-summary interface regression and clarify applicability checks for public defect reports.
- Separate each database preparation invocation into a fresh operation root; canonical resource paths remain stable.
- Production claims remain gated on clean Linux environments, real reference/tool smoke tests, scientific regression and Slurm acceptance.

No historical study results or prior production acceptance are inherited by this version.
