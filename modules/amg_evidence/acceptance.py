"""Acceptance checks for the amg_evidence output tables."""

from control.acceptance_helpers import FAIL, PASS, module_table, result


AMG_TIERS = {"high_confidence", "review", "not_supported"}


def check_amg(run):
    name, module = "amg_genes_in_catalog_with_known_tier", "amg_evidence"
    rows, fields, why = module_table(run, module, "genes.tsv")
    if rows is None:
        return [result(name, module, *why)]
    if not {"scaffold", "evidence_tier"} <= set(fields):
        return [result(name, module, FAIL, "genes.tsv has no scaffold or evidence_tier column")]
    problems = [
        f"{row['scaffold']}: evidence_tier {row['evidence_tier']!r}"
        for row in rows
        if row["evidence_tier"] not in AMG_TIERS
    ]
    catalog, why = run.catalog()
    note = ""
    if catalog is None:
        note = f"; vOTUs not compared with the catalog ({why})"
    else:
        problems += [
            f"vOTU not in catalog: {v}" for v in sorted({r["scaffold"] for r in rows} - set(catalog))
        ]
    return [result(name, module, FAIL if problems else PASS, f"{len(rows)} genes{note}", problems)]


CHECKS = ((100, check_amg),)
LEGACY_EXPORTS = {
    "AMG_TIERS": AMG_TIERS,
}
