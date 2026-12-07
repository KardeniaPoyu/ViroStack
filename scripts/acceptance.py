#!/usr/bin/env python3
"""Read-only acceptance report and evidence DRAFT for a finished run; stage acceptance records.

    python scripts/acceptance.py --run RUN [--output FILE.md] [--json FILE.json]
    python scripts/acceptance.py --run RUN --evidence-row MODULE
    python scripts/acceptance.py --run RUN --stage NAME [--note TEXT] [--dry-run] [--json FILE.json]

Reads the run's own records (latest attempt's effective configuration, module states, products
receipt, result tables) and checks invariants of the enabled modules. Each check is PASS, FAIL or
SKIP with a reason. Nothing is written inside RUN; the report goes to stdout unless --output is
given. Exit code 0 when no check failed, 1 otherwise, 2 when RUN is not a run directory.

The "Evidence draft" section collects what docs/development/evidence.md asks a promotion to
record. It is a draft for a person to complete; this script never edits evidence.md.

--stage NAME accepts a stage between pieces of a staged run (control/stage_acceptance.py): every
enabled module of NAME and of the earlier stages must have finished (accepted status.json states,
declared outputs present and recorded as completed products). Then it writes the one file it ever
writes inside a run, RUN/stages/NAME.accepted.json, which no rule reads, so nothing reruns. Refusals
carry an STG code: exit 1 when the stage is not complete, 2 for the others (running or interrupted,
accepted before, no stage targets recorded). --dry-run checks and prints the record without writing.
"""

import argparse
import csv
import json
import re
import sys
from functools import cache
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow/scripts"))
from control.acceptance_helpers import FAIL, PASS, SKIP, number, result, rows_of  # noqa: E402
from control.acceptance_helpers import EXAMPLES as EXAMPLES  # noqa: E402
from control.acceptance_helpers import module_table as module_table  # noqa: E402
from control.acceptance_registry import load_checks  # noqa: E402
from control.config import MODULES  # noqa: E402
from control.errors import render_error  # noqa: E402
from control.identity import IdentityError, file_hash, identify_path  # noqa: E402
from control.module_api import load_api  # noqa: E402
from control.stage_acceptance import ACCEPTED_STATES, NO_STATUS, accept_stage, file_entry  # noqa: E402
from control.stages import load_stages  # noqa: E402
from control.status import (  # noqa: E402
    effective_config,
    inspect_guard,
    list_attempts,
    module_states,
    read_json,
    recorded_state,
    recorded_samples,
    selected_modules,
)
from functional_summary.summarize import status_row  # noqa: E402
from lib.states import COMPLETED, EMPTY_CANDIDATES  # noqa: E402
from summary.source_branches import is_host_prediction  # noqa: E402

SCHEMA = "virostack.acceptance/1"


@cache
def _input_api(name):
    return load_api(ROOT, name)


def fasta_ids(path):
    return _input_api("catalog_acceptance_inputs").fasta_ids(path)


def inside(run, path):
    path = Path(path).resolve()
    return path == run or run in path.parents


class Run:
    def __init__(self, run):
        self.run = Path(run).resolve()
        attempts = list_attempts(self.run, inspect_guard(self.run))
        self.attempt = attempts[-1] if attempts else None
        self.effective = effective_config(self.run, self.attempt) or {}
        self.modules = selected_modules(self.run, self.attempt)
        self.states = module_states(self.run, self.modules)
        self.record = read_json(self.run / "provenance/run.json") or {}
        self.identity = self.record.get("scientific_identity") or {}
        self.products = read_json(self.run / "provenance/products.json") or {}
        self.results = self.run / "results"

    def enabled(self, name):
        return name in self.modules

    def abundance(self, metric):
        return _input_api("abundance_acceptance_inputs").abundance(self, metric)

    def has_abundance(self):
        """The run computed its abundance set or reused one from another run (`extend --from-run`)."""
        return _input_api("abundance_acceptance_inputs").has_abundance(self)

    def catalog_path(self):
        return _input_api("catalog_acceptance_inputs").catalog_path(self)

    def catalog(self):
        return _input_api("catalog_acceptance_inputs").catalog(self)

    def samples(self):
        try:
            return sorted(recorded_samples(self.effective))
        except (OSError, KeyError, csv.Error):
            return []


def checked_output(run, path, entry=None):
    """Verify a published file with its receipt, or an in-run file outside results/."""
    relative = path.relative_to(run.run)
    covered = relative.parts[0] == "results"
    if covered and entry is None:
        files = run.products.get("files") or {}
        entry = files.get(relative.as_posix(), files.get(str(relative)))
    if entry is not None and not isinstance(entry, dict):
        raise ValueError(f"{relative}: malformed file receipt")
    checked, problems = file_entry(run.run, relative.as_posix(), entry, covered)
    if problems:
        raise ValueError(problems[0])
    return checked


def functional_evidence(run):
    root = run.results / "functional_annotation"
    manifest = root / "files.json"
    checked_output(run, manifest)
    record = read_json(manifest)
    if (
        recorded_state(record) != COMPLETED
        or not isinstance(record.get("files"), list)
        or not record["files"]
    ):
        raise ValueError("functional delivery has no completed file list")
    delivered = set()
    for entry in record["files"]:
        if not isinstance(entry, dict) or not isinstance(entry.get("path"), str):
            raise ValueError("functional delivery has a malformed file entry")
        path = Path(entry["path"])
        relative = path.relative_to(root)
        if relative in delivered:
            raise ValueError(f"duplicate functional output: {relative}")
        checked_output(run, path, entry)
        delivered.add(relative)
    params = run.effective["modules"]["functional_annotation"]["parameters"]
    states = []
    required = set()
    for kind, key, suffix in (("diamond", "diamond_databases", ".tsv"), ("hmm", "hmm_profiles", ".tbl")):
        for panel in params.get(key, []):
            status = Path(kind) / f"{panel}.status.tsv"
            if status not in delivered:
                raise ValueError(f"missing status for configured panel {panel}")
            states.append(status_row(root / status, panel)["status"])
            required.add(Path(kind) / f"{panel}{suffix}")
    if params.get("amrfinder"):
        required.update(Path("amrfinderplus") / name for name in ("hits.tsv", "summary.tsv"))
    if params.get("resfinder"):
        required.add(Path("resfinder/hits.tsv"))
    missing = required - delivered
    if missing:
        raise ValueError(f"missing configured functional output: {min(missing)}")
    only_empty_panels = states and set(states) == {"no_query_sequences"}
    other_searches = params.get("amrfinder") or params.get("resfinder")
    state = EMPTY_CANDIDATES if only_empty_panels and not other_searches else COMPLETED
    return state, f"verified functional delivery and {len(states)} configured panel status record(s)"


def host_evidence(run):
    params = run.effective["modules"]["host_prediction"]["parameters"]
    modes = ("prediction", "custom_prediction") if params.get("mode") == "both" else ("prediction",)
    states = set()
    tables = {f"Host_prediction_to_{rank}_m90.tsv" for rank in ("genus", "genome")}
    for mode in modes:
        root = run.results / "host_prediction" / mode
        receipt = root / "predictions.json"
        checked_output(run, receipt)
        record = read_json(receipt) or {}
        state = record.get("status")
        files = record.get("files")
        if state == "no_viral_sequences" and files == []:
            states.add(EMPTY_CANDIDATES)
            continue
        if state != COMPLETED or not isinstance(files, list) or len(files) != len(tables):
            raise ValueError(f"{mode}: invalid iPHoP prediction receipt")
        found = set()
        for entry in files:
            if not isinstance(entry, dict) or not isinstance(entry.get("path"), str):
                raise ValueError(f"{mode}: malformed iPHoP table receipt")
            path = Path(entry["path"])
            if path.parent != root / "native" or path.name not in tables or path.name in found:
                raise ValueError(f"{mode}: unexpected iPHoP prediction table")
            checked = checked_output(run, path)
            if not checked["bytes"] or checked["receipt_sha256"] != entry.get("sha256"):
                raise ValueError(f"{mode}: {path.name} differs from the iPHoP prediction receipt")
            found.add(path.name)
        states.add(COMPLETED)
    state = COMPLETED if COMPLETED in states else EMPTY_CANDIDATES
    return state, f"verified iPHoP evidence for {', '.join(modes)} ({', '.join(sorted(states))})"


def gene_sharing_evidence(run):
    root = run.results / "gene_sharing/summary"
    for name in (
        "query_assignments.tsv",
        "reference_assignments.tsv",
        "prediction_evidence.tsv",
        "summary.json",
    ):
        if not checked_output(run, root / name)["bytes"]:
            raise ValueError(f"empty vConTACT3 summary product: {name}")
    summary = read_json(root / "summary.json") or {}
    receipt = run.run / "work/gene_sharing/accepted/vcontact3_accepted.json"
    checked_output(run, receipt)
    record = read_json(receipt) or {}
    state = record.get("status")
    if state not in ("computed", "no_candidates") or summary.get("status") != state:
        raise ValueError("vConTACT3 completion receipt and summary have inconsistent or missing states")
    if summary.get("manifest_sha256") != file_hash(receipt):
        raise ValueError("vConTACT3 summary does not match its completion receipt")
    return (
        COMPLETED if state == "computed" else EMPTY_CANDIDATES,
        f"verified vConTACT3 receipt and summary ({state})",
    )


def report_evidence(run):
    if not checked_output(run, run.run / "report/index.html")["bytes"]:
        raise ValueError("report/index.html is empty")
    return NO_STATUS, "verified non-empty report/index.html (file only, no producer status)"


NATIVE_EVIDENCE = {
    "functional_annotation": functional_evidence,
    "gene_sharing": gene_sharing_evidence,
    "host_prediction": host_evidence,
    "report": report_evidence,
}


def check_module_states(run):
    if not run.modules:
        return [result("module_status", "run", SKIP, "no enabled modules recorded for this run")]
    state = (run.attempt or {}).get("state")
    ok = state == "succeeded"
    out = [result("attempt_succeeded", "run", PASS if ok else FAIL, f"latest attempt is {state}")]
    for name in run.modules:
        state = run.states.get(name, "unknown")
        if ok and state == "unknown" and name in NATIVE_EVIDENCE:
            try:
                recorded, detail = NATIVE_EVIDENCE[name](run)
            except (OSError, ValueError, KeyError, TypeError, csv.Error) as exc:
                out.append(result("module_status", name, FAIL, str(exc)))
            else:
                run.states[name] = recorded
                out.append(result("module_status", name, PASS, detail))
            continue
        # status.json uses the public result states (workflow/scripts/lib/states.py); a per-sample
        # module reports "mixed: a=1, b=2". Valid empty results pass and are named for the reader.
        words = set(re.findall(r"[a-z_]+(?==)", state)) if state.startswith("mixed:") else {state}
        bad = words - ACCEPTED_STATES
        note = "" if words == {COMPLETED} else " (includes a valid empty result; confirm it is expected)"
        detail = f"status is {state}" + ("" if bad else note)
        out.append(result("module_status", name, FAIL if bad else PASS, detail))
    return out


def check_external_inputs(run):
    name = "external_inputs_match_recorded_sha256"
    out = []
    reuse = run.effective.get("reuse")
    for entry in (reuse.get("entries") if isinstance(reuse, dict) else None) or []:
        path = Path(str(entry.get("path")))
        if not path.is_file():
            out.append(result(name, "inputs", FAIL, f"reused file is missing: {path}"))
            continue
        same = file_hash(path) == entry.get("sha256")
        text = "matches" if same else "differs"
        out.append(result(name, "inputs", PASS if same else FAIL, f"reused {path}: sha256 {text}"))
    recorded = set(run.identity.get("input_contents") or [])
    for role, value in sorted((run.effective.get("inputs") or {}).items()):
        if not value or not isinstance(value, str) or role == "abundance_set":  # a product name, not a file
            continue
        if not recorded:
            out.append(result(name, "inputs", SKIP, f"inputs.{role}: no content identity recorded"))
            continue
        try:
            content = identify_path(value)["content_identity"]
        except (IdentityError, OSError) as exc:
            out.append(result(name, "inputs", FAIL, f"inputs.{role}: {exc}"))
            continue
        same = content in recorded
        text = "matches the recorded content" if same else "content differs from what the run recorded"
        out.append(result(name, "inputs", PASS if same else FAIL, f"inputs.{role} {value}: {text}"))
    return out or [result(name, "inputs", SKIP, "the run has no imported external inputs")]


@cache
def _ordered_checks():
    # Every historical check must still run, including SKIP rows for disabled modules.
    return load_checks(
        ROOT, ((0, check_module_states), (60, check_external_inputs)), required_positions=range(0, 101, 10)
    )


def __getattr__(name):
    if name.startswith("_"):
        raise AttributeError(name)
    checks, exports = _ordered_checks()
    if name == "CHECKS":
        return checks
    if name in exports:
        return exports[name]
    raise AttributeError(name)


def tool_versions(run, module):
    """["tool 1.2.9", ...] for the tools the module ran, from the run's environment records."""
    environments = run.identity.get("environments") or {}
    versions = {}
    for record in environments.values():
        if not isinstance(record, dict):
            continue
        for package in (record.get("conda") or []) + (record.get("python_distributions") or []):
            if isinstance(package, dict) and package.get("name"):
                versions.setdefault(str(package["name"]).lower(), package.get("version"))
    try:
        from control.methods import module_tools

        settings = (run.effective.get("modules") or {}).get(module, {}).get("parameters") or {}
        tools = module_tools(module, settings, run.effective)
    except Exception as exc:  # noqa: BLE001 - a draft line, never a reason to fail the report
        return [f"(tool list unavailable: {type(exc).__name__}: {exc})"]
    return [f"{tool} {versions.get(tool.lower()) or '(version not recorded)'}" for tool in tools]


def benchmarks(run, module):
    """[(rule file, jobs, total seconds, max RSS MB)] from RUN/logs/MODULE/**/*.benchmark.tsv."""
    grouped = {}
    for path in sorted((run.run / "logs" / module).rglob("*.benchmark.tsv")):
        try:
            rows, _ = rows_of(path)
        except (OSError, csv.Error, UnicodeDecodeError):
            continue
        entry = grouped.setdefault(path.name.removesuffix(".benchmark.tsv"), [0, 0.0, 0.0])
        for row in rows:
            entry[0] += 1
            entry[1] += number(row.get("s")) or 0.0
            entry[2] = max(entry[2], number(row.get("max_rss")) or 0.0)
    return [(name, *values) for name, values in sorted(grouped.items())]


def result_counts(run, module):
    directory = run.results / module
    prefix = f"results/{module}/"
    recorded = sum(1 for key in run.products.get("files") or {} if key.startswith(prefix))
    tables = []
    for path in sorted(directory.glob("*.tsv")) if directory.is_dir() else []:
        with path.open(encoding="utf-8", errors="replace") as handle:
            tables.append((path.name, max(sum(1 for _ in handle) - 1, 0)))
    return recorded, tables


def evidence_draft(run):
    catalog, _ = run.catalog()
    databases = run.identity.get("databases") or {}
    draft = {}
    for module in run.modules:
        recorded, tables = result_counts(run, module)
        draft[module] = {
            "status": run.states.get(module, "unknown"),
            "tools": tool_versions(run, module),
            "samples": len(run.samples()),
            "votus": len(set(catalog)) if catalog is not None else None,
            "benchmarks": [
                {"rule": n, "jobs": j, "seconds": round(s, 1), "max_rss_mb": round(r, 1)}
                for n, j, s, r in benchmarks(run, module)
            ],
            "recorded_files": recorded,
            "tables": [{"file": name, "rows": count} for name, count in tables],
        }
    return {
        "run_identity": run.record.get("identity"),
        "release": (run.attempt or {}).get("release"),
        "databases": {
            name: {"version": item.get("version"), "content_identity": item.get("content_identity")}
            for name, item in sorted(databases.items())
            if isinstance(item, dict)
        },
        "modules": draft,
    }


def build_report(run_dir):
    run = Run(run_dir)
    registered = globals()["CHECKS"] if "CHECKS" in globals() else _ordered_checks()[0]
    checks = [item for check in registered for item in check(run)]
    counts = {state: sum(1 for item in checks if item["state"] == state) for state in (PASS, FAIL, SKIP)}
    return {
        "schema": SCHEMA,
        "run": str(run.run),
        "attempt": (run.attempt or {}).get("attempt"),
        "attempt_state": (run.attempt or {}).get("state"),
        "modules": run.states,
        "checks": checks,
        "summary": counts,
        "evidence_draft": evidence_draft(run),
    }


def evidence_row(report, module):
    """One DRAFT row for the "By module" table of docs/development/evidence.md, or None."""
    draft = report["evidence_draft"]
    item = draft["modules"].get(module)
    if item is None:
        return None
    checks = [c for c in report["checks"] if c["module"] == module]
    counts = ", ".join(f"{sum(1 for c in checks if c['state'] == s)} {s}" for s in (PASS, FAIL, SKIP))
    votus = "unknown" if item["votus"] is None else item["votus"]
    record = (
        f"DRAFT from run `{Path(report['run']).name}` (identity {str(draft['run_identity'] or '?')[:12]}, "
        f"release {draft['release'] or '?'}): status {item['status']}; "
        f"tools {', '.join(item['tools']) or 'none listed'}; {item['samples']} samples, {votus} catalog vOTUs; "
        f"{item['recorded_files']} files in the products receipt; acceptance checks {counts}"
    )
    cells = [module, "L? (to decide)", record, "... (to decide)", "... (to decide)"]
    return "| " + " | ".join(str(cell).replace("|", "/") for cell in cells) + " |"


def render(report):
    counts = report["summary"]
    lines = [
        f"# Acceptance report: {Path(report['run']).name}",
        "",
        f"Run: `{report['run']}`  ",
        f"Latest attempt: {report['attempt']} ({report['attempt_state']})  ",
        f"Checks: {counts[PASS]} PASS, {counts[FAIL]} FAIL, {counts[SKIP]} SKIP",
        "",
        "These checks test invariants of the result tables. PASS is not scientific acceptance.",
        "",
        "## Checks",
        "",
        "| Result | Module | Check | Detail |",
        "|---|---|---|---|",
    ]
    for item in report["checks"]:
        detail = item["detail"].replace("|", "\\|")
        lines.append(f"| {item['state']} | {item['module']} | {item['check']} | {detail} |")
    failed = [item for item in report["checks"] if item["state"] == FAIL and item.get("examples")]
    if failed:
        lines += ["", "### Failing rows", ""]
        for item in failed:
            more = item["count"] - len(item["examples"])
            lines.append(f"- {item['check']} ({item['module']}): {item['count']} problem(s)")
            lines += [f"  - {example}" for example in item["examples"]]
            if more > 0:
                lines.append(f"  - ... and {more} more")
    draft = report["evidence_draft"]
    lines += [
        "",
        "## Evidence draft (DRAFT, not a verification record)",
        "",
        "Collected from the run's own records for a person to complete and review before anything",
        "is copied into docs/development/evidence.md. This script does not edit that file.",
        "",
        f"- run identity: {draft['run_identity'] or '(not recorded)'}",
        f"- release: {draft['release'] or '(not recorded)'}",
    ]
    if draft["databases"]:
        for name, item in draft["databases"].items():
            lines.append(
                f"- database {name}: version {item['version'] or '?'}, "
                f"content {str(item['content_identity'] or '?')[:16]}"
            )
    else:
        lines.append("- databases: none recorded by the run")
    for module, item in draft["modules"].items():
        votus = "unknown" if item["votus"] is None else item["votus"]
        lines += [
            "",
            f"### {module} (DRAFT)",
            "",
            f"- status: {item['status']}",
            f"- tool versions: {', '.join(item['tools']) or '(none listed for this module)'}",
            f"- input size: {item['samples']} samples, {votus} catalog vOTUs",
            f"- result: {item['recorded_files']} files in the products receipt"
            + "".join(f"; {t['file']} {t['rows']} rows" for t in item["tables"]),
        ]
        if item["benchmarks"]:
            lines.append("- runtime per rule (benchmark files):")
            lines += [
                f"  - {b['rule']}: {b['jobs']} job(s), {b['seconds']} s total, max RSS {b['max_rss_mb']} MB"
                for b in item["benchmarks"]
            ]
        else:
            lines.append("- runtime per rule: no benchmark files under logs/" + module)
        lines.append("- remaining limits: ... (to be written by the person who reviewed the results)")
    return "\n".join(lines) + "\n"


def render_stage(record, path, written):
    lines = [
        f"Stage {record['stage']} (with {', '.join(record['stages'][:-1]) or 'no earlier stage'}): complete",
        f"Latest attempt: {record['attempt']['attempt']} ({record['attempt']['state']})",
        "Modules:",
    ]
    for name, item in record["modules"].items():
        outputs = f"{item['declared_outputs']} declared output(s)"
        lines.append(f"  {name} [{item['stage']}]: status {item['status']}, {outputs}")
    lines.append(f"Files checked: {len(record['files'])}")
    lines += [f"WARNING: {text}" for text in record.get("warnings", [])]
    if written:
        lines.append(f"Accepted: {path}")
    else:
        lines.append(f"Dry run: nothing written; the record would be {path}")
    lines.append(SCOPE_NOTE)
    return "\n".join(lines) + "\n"


SCOPE_NOTE = "This records workflow completeness, not scientific acceptance of the results."


def stage_main(run, args):
    """--stage: check the stage, then write its record unless --dry-run (exit 0, 1 incomplete, 2 refused)."""
    try:
        path, record = accept_stage(run, args.stage, note=args.note, write=not args.dry_run)
    except IdentityError as exc:
        for problem in getattr(exc, "problems", []):
            print(f"PROBLEM: {problem}", file=sys.stderr)
        print("\n".join(render_error(exc, run=run)), file=sys.stderr)
        return 1 if exc.code == "STG002" else 2
    sys.stdout.write(render_stage(record, path, written=not args.dry_run))
    if args.json:
        args.json.write_text(json.dumps(record, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return 0


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument(
        "--run", required=True, type=Path, help="run directory (only read, except the --stage record)"
    )
    parser.add_argument("--output", type=Path, help="write the Markdown report here instead of stdout")
    parser.add_argument("--json", type=Path, help="also write the report as JSON")
    parser.add_argument(
        "--evidence-row",
        metavar="MODULE",
        help="print only one DRAFT row for the By module table of docs/development/evidence.md",
    )
    parser.add_argument(
        "--stage",
        metavar="NAME",
        choices=[name for name, _ in load_stages(ROOT, MODULES)],
        help="accept this stage (config/stages.yaml) and the earlier ones: check, then write "
        "RUN/stages/NAME.accepted.json, a record no rule reads",
    )
    parser.add_argument("--note", help="with --stage: what the person checked, kept in the record")
    parser.add_argument(
        "--dry-run", action="store_true", help="with --stage: check and print the record, write nothing"
    )
    args = parser.parse_args(argv)
    if args.stage is None and (args.note is not None or args.dry_run):
        parser.error("--note and --dry-run go with --stage")
    if args.stage is not None and (args.output or args.evidence_row):
        parser.error("--stage does not take --output or --evidence-row")
    run = args.run.resolve()
    if args.stage is None and not (run / "provenance").is_dir():
        print(f"ERROR IDN001: Not a run directory: {run}", file=sys.stderr)
        print("NEXT: pass the run.directory of a run", file=sys.stderr)
        return 2
    for target in (args.output, args.json):
        if target is not None and inside(run, target):
            print(
                f"ERROR: {target} is inside the run; acceptance never writes into a run except its "
                "--stage record.\n"
                "NEXT: choose a path outside RUN",
                file=sys.stderr,
            )
            return 2
    if args.stage is not None:
        return stage_main(run, args)
    report = build_report(run)
    if args.evidence_row:
        row = evidence_row(report, args.evidence_row)
        if row is None:
            print(f"ERROR: {args.evidence_row} is not an enabled module of this run", file=sys.stderr)
            print("NEXT: choose one of: " + ", ".join(report["evidence_draft"]["modules"]), file=sys.stderr)
            return 2
        text = row + "\n"
    else:
        text = render(report)
    if args.output:
        args.output.write_text(text, encoding="utf-8")
    else:
        sys.stdout.write(text)
    if args.json:
        args.json.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return 1 if report["summary"][FAIL] else 0


if __name__ == "__main__":
    raise SystemExit(main())
