"""Checks of this module’s established result files."""

from verification.support import done, failure, not_applicable, samples_or_reason, some


def check_amg_samples(run):
    tables = [path for path in run.module_tables("amg_evidence") if "positive_samples" in run.table(path)[0]]
    genes = run.external(run.parameter("result_summary", "extensions", "amg_genes"))
    if genes is not None and genes.is_file() and "positive_samples" in run.table(genes)[0]:
        tables.append(genes)
    if not tables:
        return not_applicable(
            "no AMG gene table with positive_samples: amg_evidence is not in this run, or its table "
            "predates 2026-11-20 (audit V44)"
        )
    samples, reason = samples_or_reason(run)
    if samples is None:
        return reason
    failures = []
    for path in tables:
        cells = run.table(path)[1]["positive_samples"]
        names = {name.strip() for cell in cells for name in cell.split(";")} - {""}
        if names - samples:
            reason = f"positive_samples that are not samples of the run: {some(names - samples)}"
            failures.append(failure(run.show(path), reason))
    return done(f"{len(tables)} AMG gene tables against {len(samples)} samples", failures)
