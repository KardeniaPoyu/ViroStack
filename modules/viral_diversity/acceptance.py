"""Acceptance checks for the viral_diversity output tables."""

from control.acceptance_helpers import FAIL, PASS, SKIP, module_table, number, result


def check_diversity(run):
    module, out = "viral_diversity", []
    name = "alpha_one_row_per_sample"
    rows, fields, why = module_table(run, module, "alpha.tsv")
    samples = run.samples()
    if rows is None:
        out.append(result(name, module, *why))
    elif "sample" not in fields:
        out.append(result(name, module, FAIL, "alpha.tsv has no sample column"))
    elif not samples:
        out.append(result(name, module, SKIP, "the recorded sample table is not readable"))
    else:
        seen = [row["sample"] for row in rows]
        problems = [f"duplicate {v}" for v in sorted({v for v in seen if seen.count(v) > 1})]
        problems += [f"missing {v}" for v in sorted(set(samples) - set(seen))]
        problems += [f"not in the run {v}" for v in sorted(set(seen) - set(samples))]
        detail = f"{len(rows)} rows, {len(samples)} samples"
        out.append(result(name, module, FAIL if problems else PASS, detail, problems))
    name = "bray_curtis_is_a_distance_matrix"
    rows, fields, why = module_table(run, module, "bray_curtis.tsv")
    if rows is None:
        return out + [result(name, module, *why)]
    if not fields:
        return out + [result(name, module, FAIL, "bray_curtis.tsv is empty")]
    columns = fields[1:]
    labels = [row[fields[0]] for row in rows]
    problems = []
    if sorted(labels) != sorted(columns) or len(set(labels)) != len(labels):
        problems.append(f"not square: {len(labels)} row labels, {len(columns)} columns")
    if samples:
        problems += [f"not a sample of the run: {v}" for v in sorted(set(labels) - set(samples))]
    cells = {(row[fields[0]], c): (row.get(c) or "").strip() for row in rows for c in columns}
    for (a, b), text in sorted(cells.items()):
        if not text:  # a sample without abundance has no distance
            continue
        value = number(text)
        if value is None or not -1e-9 <= value <= 1 + 1e-9:
            problems.append(f"{a},{b}: {text} is outside [0,1]")
        elif a == b and abs(value) > 1e-9:
            problems.append(f"{a},{a}: diagonal is {text}")
        elif a < b and cells.get((b, a)):
            other = number(cells[(b, a)])
            if other is None or abs(other - value) > 1e-9:
                problems.append(f"{a},{b}: {text} but {b},{a}: {cells[(b, a)]}")
    detail = f"{len(labels)} x {len(columns)}"
    return out + [result(name, module, FAIL if problems else PASS, detail, problems)]


CHECKS = ((80, check_diversity),)
