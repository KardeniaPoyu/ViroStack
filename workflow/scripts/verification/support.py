"""Shared row readers and report vocabulary for the legacy result checks."""

import csv
import json
import math
from collections import Counter
from pathlib import Path

from control.status import is_status_name, recorded_state
from lib.states import PUBLIC
from verification.registry import legacy_verification

PASS, FAIL, NOT_APPLICABLE = "pass", "fail", "not_applicable"
TPM_TOTAL = 1e6
EXAMPLES = 5
NO_VALUE = {"", "NA"}
VOTU_COLUMNS, NOT_RESULT_STATES = legacy_verification(Path(__file__).resolve().parents[3])
SUMMARY_STATUS_KEYS = ("state", "abundance", "lifestyle", "host")
EXPLICIT_POLICY = "explicit"
THIS_RUN, IMPORTED = "this_run", "imported"


def some(names, limit=EXAMPLES):
    listed = sorted(str(name) for name in names)
    more = f" (and {len(listed) - limit} more)" if len(listed) > limit else ""
    return ", ".join(listed[:limit]) + more


def failure(file, reason):
    return {"file": str(file), "reason": reason}


def done(detail, failures):
    return (FAIL if failures else PASS), detail, failures


def not_applicable(why):
    return NOT_APPLICABLE, why, []


def number(text):
    try:
        value = float(text)
    except (TypeError, ValueError):
        return None
    return value if math.isfinite(value) else None


def integer(text):
    try:
        return int(str(text).strip())
    except (TypeError, ValueError):
        return None


def is_state_column(column):
    return column == "state" or column.endswith("_state")


def tsv_rows(path):
    with Path(path).open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        return list(reader.fieldnames or []), list(reader)


def samples_or_reason(run):
    samples = run.samples
    if samples.ids is not None:
        return samples.ids, None
    failures = [failure(run.effective.get("samples") or "", samples.why)] if samples.state == FAIL else []
    return None, (samples.state, samples.why, failures)


def check_status_records(run):
    records = sorted(path for path in run.module_tables("", "*.json") if is_status_name(path.name))
    if not records:
        return not_applicable("no status record under results/")
    failures, older = [], Counter()
    for path in records:
        where = run.show(path)
        try:
            record = json.loads(path.read_text(encoding="utf-8"))
        except (OSError, ValueError) as exc:
            failures.append(failure(where, f"not readable as JSON: {exc}"))
            continue
        try:
            state = recorded_state(record)
        except ValueError as exc:
            reason = f"{exc}; a status record holds a public state word of lib/states.py or one it translates"
            failures.append(failure(where, reason))
            continue
        word = (
            record.get("state")
            if isinstance(record.get("state"), str) and record["state"]
            else record["status"]
        )
        if word not in PUBLIC:
            older[f"{word} -> {state}"] += 1
    detail = f"{len(records)} status records under results/"
    if older:
        detail += "; older words lib/states.py translates: " + ", ".join(
            f"{k} ({v})" for k, v in sorted(older.items())
        )
    return done(detail, failures)
