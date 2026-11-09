# Working in this repository

Use `skills/virome-use/SKILL.md` for project configuration, preparation, execution and diagnosis. Use `skills/virome-maintain/SKILL.md` when changing code, methods, resources or public interfaces. Read only the referenced material needed for the current task.

- Code/templates are shared and may be read-only. User configuration, results, diagnostics and run state belong outside this checkout.
- Snakemake owns the computational DAG, scheduling and retries. Do not add a parallel scheduler or infer dependencies from documentation alone.
- A disabled module must not execute through any entrypoint. Accept explicit existing inputs without fabricating producer outputs or success markers.
- Preserve methods unless a method change is part of the task. Report tool, model, database, threshold, identifier or output-semantics changes separately from refactoring.
- Fixes require a reproducer or focused regression test. Shared interface changes also require direct consumer tests and a schema/protocol compatibility decision.
- Never edit an active or queued job's immutable release. Code/method changes use a new release and run; permitted scheduling-only retries retain attempt history.
- Follow the user's authorization. Do not infer permission to publish, send data, cancel jobs or delete results from permission to inspect or repair.
- Do not write credentials, complete environment dumps or private research data into issues, documentation or source control.
- Report verification precisely: configuration/DAG checks, environment creation, true tool execution and scientific acceptance are different levels.

Architecture and module responsibilities: `docs/development/architecture.md`. Tests and readiness: `docs/development/validation.md`. No private historical workspace is needed to use or maintain this project.
