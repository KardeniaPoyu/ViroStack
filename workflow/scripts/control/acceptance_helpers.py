"""Shared formatting and saved-table reading for acceptance checks."""

import csv
from pathlib import Path

PASS, FAIL, SKIP = "PASS", "FAIL", "SKIP"
EXAMPLES = 5


def rows_of(path):
    with Path(path).open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        return list(reader), list(reader.fieldnames or [])


def number(text):
    try:
        return float(text)
    except (TypeError, ValueError):
        return None


def result(check, module, state, detail, examples=()):
    examples = list(examples)
    item = {"check": check, "module": module, "state": state, "detail": detail}
    if examples:
        item["examples"] = examples[:EXAMPLES]
        item["count"] = len(examples)
    return item


def module_table(run, module, relative):
    """(rows, fields, None) or (None, None, (state, why)) for a table of an enabled module."""
    if not run.enabled(module):
        return None, None, (SKIP, f"{module} is not enabled")
    path = run.results / module / relative
    if not path.is_file():
        return None, None, (FAIL, f"missing {path.relative_to(run.run)}")
    rows, fields = rows_of(path)
    return rows, fields, None
