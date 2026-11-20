"""Acceptance checks for the result_summary output tables."""

import re

from control.acceptance_helpers import FAIL, PASS, SKIP, number, result, rows_of


SCORE = re.compile(r"\(([^()]*)\)\s*$")


def annotation(run):
    path = run.results / "result_summary/annotation.tsv"
    if not run.enabled("result_summary"):
        return None, None, "result_summary is not enabled"
    if not path.is_file():
        return None, None, f"missing {path.relative_to(run.run)}"
    rows, fields = rows_of(path)
    return rows, fields, None


def check_annotation_rows(run):
    name = "annotation_one_row_per_votu"
    rows, fields, why = annotation(run)
    if rows is None:
        state = SKIP if not run.enabled("result_summary") else FAIL
        return [result(name, "result_summary", state, why)]
    catalog, why = run.catalog()
    if catalog is None:
        return [result(name, "result_summary", SKIP, why)]
    if "votu" not in fields:
        return [result(name, "result_summary", FAIL, "annotation.tsv has no votu column")]
    seen = [row["votu"] for row in rows]
    problems = [f"duplicate {v}" for v in sorted({v for v in seen if seen.count(v) > 1})]
    problems += [f"missing {v}" for v in sorted(set(catalog) - set(seen))]
    problems += [f"not in catalog {v}" for v in sorted(set(seen) - set(catalog))]
    detail = f"{len(rows)} rows, {len(set(catalog))} catalog vOTUs"
    return [result(name, "result_summary", FAIL if problems else PASS, detail, problems)]


def check_iphop(run):
    name = "iphop_best_score_is_max_candidate"
    rows, fields, why = annotation(run)
    if rows is None:
        return [result(name, "result_summary", SKIP, why)]
    needed = {"iphop_candidate_count", "iphop_confidence_score", "iphop_candidates"}
    if not needed <= set(fields):
        return [result(name, "result_summary", SKIP, "annotation.tsv has no iPHoP candidate columns")]
    bad, checked = [], 0
    for row in rows:
        count = number(row.get("iphop_candidate_count"))
        if count is None or count <= 1:
            continue
        checked += 1
        scores = []
        for part in row["iphop_candidates"].split(" | "):
            match = SCORE.search(part)
            scores.append(number(match.group(1)) if match else None)
        best = number(row["iphop_confidence_score"])
        if None in scores or best is None or len(scores) != int(count):
            bad.append(f"{row.get('votu')}: unreadable candidates or score ({row['iphop_candidates']})")
        elif best != max(scores):
            bad.append(f"{row.get('votu')}: iphop_confidence_score {best:g}, max candidate {max(scores):g}")
    if not checked:
        return [result(name, "result_summary", SKIP, "no row has more than one iPHoP candidate")]
    return [result(name, "result_summary", FAIL if bad else PASS, f"{checked} multi-candidate rows", bad)]


def check_imgvr(run):
    name = "imgvr_coverage_in_unit_interval"
    rows, fields, why = annotation(run)
    if rows is None:
        return [result(name, "result_summary", SKIP, why)]
    columns = [c for c in ("imgvr_qcov", "imgvr_scov") if c in fields]
    if not columns:
        return [result(name, "result_summary", SKIP, "annotation.tsv has no imgvr_qcov/imgvr_scov columns")]
    bad, checked = [], 0
    for row in rows:
        for column in columns:
            text = (row.get(column) or "").strip()
            if not text:
                continue
            checked += 1
            value = number(text)
            if value is None or not 0 <= value <= 1:
                bad.append(f"{row.get('votu')}: {column}={text}")
    if not checked:
        return [result(name, "result_summary", SKIP, "no IMG/VR coverage values present")]
    return [result(name, "result_summary", FAIL if bad else PASS, f"{checked} values", bad)]


CHECKS = (
    (10, check_annotation_rows),
    (20, check_iphop),
    (30, check_imgvr),
)
LEGACY_EXPORTS = {
    "SCORE": SCORE,
    "annotation": annotation,
}
