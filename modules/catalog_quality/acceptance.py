"""Acceptance checks for the catalog_quality output tables."""

from control.acceptance_helpers import FAIL, PASS, module_table, number, result


def check_catalog_quality(run):
    name, module = "catalog_quality_rows_and_completeness", "catalog_quality"
    rows, fields, why = module_table(run, module, "quality_summary.tsv")
    if rows is None:
        return [result(name, module, *why)]
    key = "contig_id" if "contig_id" in fields else fields[0] if fields else None
    if key is None or "completeness" not in fields:
        return [result(name, module, FAIL, "quality_summary.tsv has no contig_id or completeness column")]
    seen = [row[key] for row in rows]
    problems = [f"duplicate {v}" for v in sorted({v for v in seen if seen.count(v) > 1})]
    catalog, why = run.catalog()
    note = ""
    if catalog is None:
        note = f"; rows not compared with the catalog ({why})"
    else:
        problems += [f"missing {v}" for v in sorted(set(catalog) - set(seen))]
        problems += [f"not in catalog {v}" for v in sorted(set(seen) - set(catalog))]
    for row in rows:
        text = (row.get("completeness") or "").strip()
        if text and text.upper() != "NA":
            value = number(text)
            if value is None or not 0 <= value <= 100:
                problems.append(f"{row[key]}: completeness={text}")
    return [result(name, module, FAIL if problems else PASS, f"{len(rows)} rows{note}", problems)]


CHECKS = ((70, check_catalog_quality),)
