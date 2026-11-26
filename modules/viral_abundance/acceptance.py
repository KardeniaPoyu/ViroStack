"""Acceptance checks for the viral_abundance output tables."""

from pathlib import Path

from control.acceptance_helpers import FAIL, PASS, SKIP, number, result, rows_of
from control.config import BREADTH_POLICY


def shown(run, path):
    """A path in the run relative to it; a reused product of another run as it is."""
    path = Path(path).resolve()
    return str(path.relative_to(run.run)) if path.is_relative_to(run.run) else str(path)


def abundance_tables(run):
    """([(module, path, vOTU set, sample set)] for the abundance tables this run has, [SKIP results]).

    The viral_abundance matrix is the TPM of the run's own default policy, from that policy's folder
    (coverm_primary/ for runs of the current default, breadth_filtered/ for runs configured that way,
    the unprefixed names for breadth_filtered runs of releases before B4-D5); the source run's when this
    run reused viral_abundance (`extend --from-run`)."""
    found, skipped = [], []
    long_table = run.results / "result_summary/abundance.tsv"
    if run.enabled("result_summary") and long_table.is_file():
        rows, fields = rows_of(long_table)
        key = "sample" if "sample" in fields else "sample_id"
        found.append(("result_summary", long_table, {r["votu"] for r in rows}, {r[key] for r in rows}))
    if run.has_abundance():
        try:
            _, matrix = run.abundance("tpm")
        except ValueError as exc:
            skipped.append(result("abundance_votus_and_samples", "viral_abundance", SKIP, str(exc)))
            matrix = None
        if matrix is not None and matrix.is_file():
            rows, fields = rows_of(matrix)
            found.append(("viral_abundance", matrix, {r[fields[0]] for r in rows}, set(fields[1:])))
    return found, skipped


def check_abundance(run):
    name = "abundance_votus_and_samples"
    tables, skipped = abundance_tables(run)
    if not tables:
        return skipped or [
            result(name, "viral_abundance", SKIP, "no abundance.tsv or default-policy votu_tpm.tsv")
        ]
    catalog, why = run.catalog()
    samples = set(run.samples())
    out = list(skipped)
    for module, path, votus, columns in tables:
        relative = shown(run, path)
        problems, notes = [], []
        if catalog is None:
            notes.append(f"vOTU subset not checked ({why})")
        else:
            problems += [f"vOTU not in catalog: {v}" for v in sorted(votus - set(catalog))]
        if not samples:
            notes.append("samples not checked (the recorded sample table is not readable)")
        else:
            problems += [f"sample without abundance: {s}" for s in sorted(samples - columns)]
            problems += [f"sample not in the run: {s}" for s in sorted(columns - samples)]
        detail = f"{relative}: {len(votus)} vOTUs, {len(columns)} samples"
        if notes:
            detail += "; " + "; ".join(notes)
        state = FAIL if problems else (SKIP if len(notes) == 2 else PASS)
        out.append(result(name, module, state, detail, problems))
    return out


def matrix(path):
    rows, fields = rows_of(path)
    return {row[fields[0]]: {c: number(row.get(c)) for c in fields[1:]} for row in rows}, fields[1:]


def check_tpm(run):
    """TPM sums and zero counts of the run's default-policy matrices.

    breadth_filtered renormalises TPM over the retained vOTU-sample pairs, so each sample sums to 1e6
    (0 without any). A CoverM policy takes CoverM's TPM over all vOTUs and sets it to 0 below the
    breadth rule without renormalising (risk R14), so a sample sums to at most 1e6: checked are no
    negative value and no sum above 1e6. In both, a zero count must have zero TPM and RPKM."""
    name, module = "tpm_sums_and_zero_counts", "viral_abundance"
    if not run.has_abundance():
        return [result(name, module, SKIP, f"{module} is not enabled")]
    try:
        policy, tpm_path = run.abundance("tpm")
        _, counts_path = run.abundance("counts")
        _, rpkm_path = run.abundance("rpkm")
    except ValueError as exc:
        return [result(name, module, SKIP, f"default abundance policy unknown: {exc}")]
    if not tpm_path.is_file():
        return [result(name, module, FAIL, f"missing {shown(run, tpm_path)}")]
    tpm, samples = matrix(tpm_path)
    renormalised = policy == BREADTH_POLICY
    problems = []
    for sample in samples:
        values = [row[sample] for row in tpm.values()]
        if None in values:
            problems.append(f"{sample}: unreadable TPM value")
            continue
        total = sum(values)
        if renormalised and abs(total - 1e6) > 1 and abs(total) > 1e-9:
            problems.append(f"{sample}: TPM sums to {total:.10g}, expected 1e6 or 0")
        if not renormalised and (total > 1e6 + 1 or min(values, default=0) < 0):
            problems.append(f"{sample}: TPM sums to {total:.10g}, expected 0 to 1e6 with no negative value")
    note = f"; zero counts not checked (no {counts_path.name})"
    if counts_path.is_file():
        note = ""
        counts, _ = matrix(counts_path)
        others = {"TPM": tpm}
        if rpkm_path.is_file():
            others["RPKM"] = matrix(rpkm_path)[0]
        for votu, row in sorted(counts.items()):
            for sample, count in sorted(row.items()):
                if count != 0:
                    continue
                for label, table in others.items():
                    value = table.get(votu, {}).get(sample)
                    if value:
                        problems.append(f"{votu} in {sample}: count 0 but {label} {value:g}")
    rule = "each sample 1e6 or 0" if renormalised else "each sample at most 1e6, not renormalised (R14)"
    detail = (
        f"{shown(run, tpm_path)} (policy {policy}; {rule}): {len(tpm)} vOTUs, {len(samples)} samples{note}"
    )
    return [result(name, module, FAIL if problems else PASS, detail, problems)]


CHECKS = (
    (50, check_abundance),
    (90, check_tpm),
)
LEGACY_EXPORTS = {
    "BREADTH_POLICY": BREADTH_POLICY,
    "abundance_tables": abundance_tables,
    "matrix": matrix,
}
