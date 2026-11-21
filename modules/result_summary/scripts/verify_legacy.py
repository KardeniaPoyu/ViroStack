"""Checks of this module’s established result files."""

from collections import Counter
from pathlib import Path

from control.config import ABUNDANCE_FILES, SUMMARY_MATRICES, recorded_default_policy
from control.status import read_json
from lib.states import COMPLETED, DISABLED, LEGACY, PUBLIC
from lib.abundance_bundle import POLICY_FOLDER_PREFIX as COVERM_PREFIX
from verification.support import (
    EXPLICIT_POLICY,
    IMPORTED,
    NOT_RESULT_STATES,
    SUMMARY_STATUS_KEYS,
    THIS_RUN,
    done,
    failure,
    is_state_column,
    not_applicable,
    some,
)

NO_SUMMARY = "result_summary is not in this run"
SOURCES = "results/result_summary/sources.tsv"
SUMMARY_STATUS = "results/result_summary/status.json"


def check_summary_set(run):
    summary = run.summary
    if summary is None:
        return not_applicable(NO_SUMMARY)
    if summary.problems:
        return done("not checked", summary.problems)
    status = summary.status
    absent = [key for key in ("abundance", "abundance_origin", "abundance_policy") if key not in status]
    if absent:
        reason = (
            f"records no {', '.join(absent)}: a result_summary of a release before 2026-11-20 (audit V48), "
            "whose abundance set cannot be confirmed"
        )
        return done("not checked", [failure(SUMMARY_STATUS, reason)])
    found = Counter(row.get("source") for row in summary.sources)
    problems = [f"no {name} row" for name in SUMMARY_MATRICES if not found[name]]
    problems += [f"{found[name]} {name} rows" for name in SUMMARY_MATRICES if found[name] > 1]
    if problems:
        return done("not checked", [failure(SOURCES, "; ".join(problems))])
    rows = {row["source"]: row for row in summary.sources if row["source"] in SUMMARY_MATRICES}
    joined, origin, policy = status["abundance"], status["abundance_origin"], status["abundance_policy"]
    detail = (
        f"abundance {joined}, abundance_origin {origin or '(none)'}, abundance_policy {policy or '(none)'}"
    )
    if joined == DISABLED:
        recorded = any(rows[name].get("state") != DISABLED or rows[name].get("path") for name in rows)
        if recorded or origin or policy:
            reason = "status.json says no abundance was joined, but a matrix, origin or policy is recorded"
            return done(detail, [failure(SOURCES, reason)])
        return done(detail, [])
    if joined != COMPLETED:
        return done(detail, [failure(SUMMARY_STATUS, f"abundance is {joined!r}, not completed or disabled")])
    failures = []
    states = {name: rows[name].get("state") for name in SUMMARY_MATRICES}
    if set(states.values()) != {COMPLETED}:
        failures.append(
            failure(SOURCES, "matrix rows not completed: " + some(f"{k} {v}" for k, v in states.items()))
        )
    origins = {name: rows[name].get("origin") or "(empty)" for name in SUMMARY_MATRICES}
    if set(origins.values()) != {origin}:
        listed = ", ".join(f"{name} {value}" for name, value in origins.items())
        reason = f"the four matrices are not one set: origins {listed}; status.json abundance_origin {origin}"
        failures.append(failure(SOURCES, reason))
    if any(not rows[name].get("path") for name in SUMMARY_MATRICES):
        failures.append(failure(SOURCES, "a completed matrix row names no path"))
        return done(detail, failures)
    located = {name: run.locate(rows[name]["path"]) for name in SUMMARY_MATRICES}
    if origin == THIS_RUN:
        failures += own_set(run, rows, located, policy)
    elif origin == IMPORTED:
        failures += imported_set(run, rows, located, policy)
    else:
        failures.append(failure(SUMMARY_STATUS, f"abundance_origin {origin!r} is not this_run or imported"))
    return done(detail, failures)


def own_set(run, rows, located, policy):
    """The run's own set: four files of one policy folder of results/viral_abundance/, whose status.json
    names the policy, which is the run's recorded default policy."""
    failures = []
    outside = [name for name, (_, inside) in located.items() if not inside]
    if outside:
        listed = ", ".join(f"{name} {rows[name]['path']}" for name in outside)
        failures.append(failure(SOURCES, f"origin this_run, but outside this run: {listed}"))
    folders = sorted({path.parent for path, inside in located.values() if inside})
    if len(folders) > 1:
        failures.append(
            failure(
                SOURCES, f"the four matrices lie in {len(folders)} folders: {some(map(run.show, folders))}"
            )
        )
    for folder in folders:
        record = read_json(folder / "status.json") or {}
        named = str(record.get("policy") or "").removeprefix(COVERM_PREFIX)
        if named != policy:
            reason = f"names policy {record.get('policy')!r}; result_summary's abundance_policy is {policy!r}"
            failures.append(failure(run.show(folder / "status.json"), reason))
    names = ABUNDANCE_FILES.get(policy) or {}
    wrong = [
        f"{name} {path.name}" for name, (path, _) in located.items() if names and path.name != names[name]
    ]
    if wrong:
        failures.append(failure(SOURCES, f"matrices under another metric's file name: {some(wrong)}"))
    try:
        default = recorded_default_policy(run.effective)
    except ValueError as exc:
        failures.append(failure(SUMMARY_STATUS, f"abundance_origin this_run, but {exc}"))
    else:
        if default != policy:
            reason = f"abundance_policy {policy}, but the run's viral_abundance.default_policy is {default}"
            failures.append(failure(SUMMARY_STATUS, reason))
    return failures


def imported_set(run, rows, located, policy):
    """An imported set: policy explicit, four files outside the run, those result_summary.imports names."""
    failures = []
    if policy != EXPLICIT_POLICY:
        reason = f"abundance_origin imported with abundance_policy {policy!r}; an imported set is 'explicit'"
        failures.append(failure(SUMMARY_STATUS, reason))
    inside = [name for name, (_, within) in located.items() if within]
    if inside:
        failures.append(failure(SOURCES, f"origin imported, but inside this run: {', '.join(inside)}"))
    imports = run.parameter("result_summary", "imports") or {}
    for name in SUMMARY_MATRICES:
        configured = run.external(imports.get(name))
        if configured is None:
            reason = f"{name} is imported, but the run's configuration sets no result_summary.imports.{name}"
            failures.append(failure(SOURCES, reason))
        elif Path(rows[name]["path"]) != configured:
            reason = f"{name} read {rows[name]['path']}, result_summary.imports.{name} is {configured}"
            failures.append(failure(SOURCES, reason))
    return failures


def check_summary_matrices(run):
    if run.summary is None:
        return not_applicable(NO_SUMMARY)
    located = run.summary_matrices()
    if len(located) != len(SUMMARY_MATRICES):
        return not_applicable("result_summary records no complete abundance set (see summary_abundance_set)")
    failures, shapes = [], {}
    for name, (path, _) in located.items():
        if not path.is_file():
            failures.append(failure(run.show(path), f"the {name} matrix result_summary joined is missing"))
            continue
        matrix = run.matrix(path)
        shapes[name] = (set(matrix.ids), matrix.header[1:], path)
    if "tpm" not in shapes:
        return done("not checked", failures)
    ids, columns, reference = shapes["tpm"]
    for name, (other_ids, other_columns, path) in shapes.items():
        if other_ids != ids:
            here, there = some(other_ids - ids) or "-", some(ids - other_ids) or "-"
            reason = f"vOTUs differ from {reference.name}: only here {here}; only there {there}"
            failures.append(failure(run.show(path), reason))
        if other_columns != columns:
            reason = f"sample columns {', '.join(other_columns)}; {reference.name} has {', '.join(columns)}"
            failures.append(failure(run.show(path), reason))
    return done(f"{len(ids)} vOTUs x {len(columns)} samples in each of the four matrices", failures)


def describe(words):
    text = f"not public state words: {some(repr(word) for word in words)}"
    older = sorted(word for word in words if word in LEGACY)
    if older:
        names = ", ".join(f"{word} for {LEGACY[word]}" for word in older)
        text += f" (older words: {names}; result_summary writes only public words since 2026-11-20, B5-D4)"
    return text


def check_summary_states(run):
    folder = run.results / "result_summary"
    if not folder.is_dir():
        if run.enabled("result_summary"):
            return done("not checked", [failure("results/result_summary", "missing")])
        return not_applicable(NO_SUMMARY)
    metadata = run.samples.columns  # the samples table's columns, which a summary table may carry
    failures, columns, records = [], 0, 0
    # abundance.tsv has no state column: past its own seven, its columns are the samples table's
    for path in [path for path in run.module_tables("result_summary") if path != folder / "abundance.tsv"]:
        names, values = run.table(path)
        for column in names:
            if is_state_column(column) and column not in NOT_RESULT_STATES and column not in metadata:
                columns += 1
                if values[column] - PUBLIC:
                    failures.append(failure(run.show(path), f"{column}: {describe(values[column] - PUBLIC)}"))
    for path in [folder / "status.json", *sorted((folder / "extensions").glob("*_status.json"))]:
        if not path.is_file():
            continue
        record = read_json(path)
        if record is None:
            failures.append(failure(run.show(path), "not a JSON object"))
            continue
        records += 1
        words = {key: record[key] for key in SUMMARY_STATUS_KEYS if key in record}
        if isinstance(record.get("source_states"), dict):
            words |= {f"source_states.{key}": value for key, value in record["source_states"].items()}
        wrong = {
            key: value for key, value in words.items() if not isinstance(value, str) or value not in PUBLIC
        }
        for key, value in sorted(wrong.items()):
            failures.append(failure(run.show(path), f"{key}: {describe({str(value)})}"))
    return done(f"{columns} state columns and {records} status records of result_summary", failures)
