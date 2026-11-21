"""Read-only run status: identity, attempts, writer guard, failures and the next safe step.

``recover_stale_guard`` is the only function here that writes; ``resume`` calls it, and only a guard whose
recorded host is this host and whose pid is dead is cleared (the interruption is recorded first).
"""

from __future__ import annotations

import csv
import getpass
import json
import os
import shlex
import socket
import uuid
from datetime import datetime, timezone
from pathlib import Path

from control.run_layout import landing_page
from typing import Callable

from control.failures import (
    config_snapshot,
    failed_jobs,
    find_snakemake_log,
    query_sacct,
    snakemake_logs_since,
)
from control.identity import (
    IdentityError,
    atomic_json,
    finish_attempt,
    now,
    readable_execution,
)
from control.monitor import brief_line, format_duration
from control.progress import read_log, timing
from control.status_schema import (
    ACTIVE_PHASES,
    QUIET_NEXT_RULES,
    SCHEMA,
    SUGGESTION_LIMIT,
)
from lib.producer_states import producer_state
from lib.states import public_state

SCHEMA_VERSION = 1  # of guard-release records; the report itself carries SCHEMA
ALIVE = "alive"
DEAD = "dead"
OTHER_HOST = "unknown_other_host"
UNREADABLE = "unreadable"
COMPARED = ("assay", "modules", "inputs")
# Slurm states of a controller job that is still alive (as in profiles/slurm-generic/status-sacct.sh).
SCHEDULER_ACTIVE = {
    "PENDING",
    "RUNNING",
    "COMPLETING",
    "CONFIGURING",
    "SUSPENDED",
    "RESIZING",
    "REQUEUED",
    "SIGNALING",
    "STAGE_OUT",
}


def host_name() -> str:
    return socket.gethostname()


def read_json(path: Path) -> dict | None:
    try:
        data = json.loads(Path(path).read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return None
    return data if isinstance(data, dict) else None


def pid_alive(pid: int) -> bool:
    try:
        os.kill(pid, 0)
    except ProcessLookupError:
        return False
    except PermissionError:
        return True
    return True


def inspect_guard(run: Path, host: str | None = None) -> dict:
    """Describe ``run/.writer`` without touching it. Liveness is only checkable on the recorded host."""
    guard = Path(run) / ".writer"
    if not guard.exists():
        return {"present": False}
    owner = read_json(guard / "owner.json")
    if owner is None or type(owner.get("pid")) is not int or owner["pid"] < 1 or not owner.get("hostname"):
        return {"present": True, "owner": None, "liveness": UNREADABLE}
    here = host or host_name()
    if owner["hostname"] != here:
        liveness = OTHER_HOST
    else:
        liveness = ALIVE if pid_alive(owner["pid"]) else DEAD
    return {"present": True, "owner": owner, "liveness": liveness, "checked_on": here}


def list_attempts(run: Path, guard: dict) -> list[dict]:
    """All attempts, oldest first; a 'running' record whose guard is gone is 'interrupted'."""
    held = (guard.get("owner") or {}).get("attempt")
    attempts = []
    for path in (Path(run) / "provenance/attempts").glob("*/record.json"):
        record = read_json(path)
        if record is None:
            continue
        state = record.get("state", "unknown")
        if state == "running" and held != record.get("attempt"):
            state = "interrupted"
        appended = read_json(path.parent / "append.json")
        attempts.append(
            {
                "attempt": record.get("attempt"),
                "state": state,
                "started": record.get("started"),
                "ended": record.get("ended"),
                "release": record.get("release"),
                "interrupted": bool(record.get("interrupted")) or state == "interrupted",
                "appended_modules": appended.get("modules", []) if appended else [],
                "until": list(record.get("until") or []),
                "execution": readable_execution(record.get("execution")),
            }
        )
    return sorted(attempts, key=lambda item: str(item["started"]))


def latest_failed_jobs(run: Path) -> list[dict]:
    """Failed jobs of the latest attempt; shared with ``diagnose``."""
    attempts = list_attempts(run, inspect_guard(run))
    return failed_jobs(Path(run), attempts[-1] if attempts else None)


def recorded_state(record: dict | None) -> str:
    """Read a public state or translate the original word from older producer records."""
    if not isinstance(record, dict):
        raise ValueError("status record is not a JSON object")
    word = record.get("state")
    if isinstance(word, str) and word:
        return public_state(word)
    word = record.get("status")
    if isinstance(word, str) and word:
        return producer_state(word)
    raise ValueError("status record has neither a state nor a status")


def summarize_states(records: list[Path]) -> str:
    seen: dict[str, int] = {}
    for path in records:
        try:
            state = recorded_state(read_json(path))
        except ValueError:
            state = UNREADABLE
        seen[state] = seen.get(state, 0) + 1
    if not seen:
        return "unknown"
    if len(seen) == 1:
        return next(iter(seen))
    return "mixed: " + ", ".join(f"{name}={count}" for name, count in sorted(seen.items()))


def is_status_name(name: str) -> bool:
    """``status.json`` and the per-sample or per-step ``*.status.json`` / ``*_status.json`` records
    (the same names the HTML report lists, control/report.py ``is_status_file``)."""
    return name == "status.json" or name.endswith((".status.json", "_status.json"))


def status_files(run: Path, module: str) -> list[Path]:
    """A module's status records: its own ``results/MODULE/status.json``, else every per-sample or
    per-step status record below ``results/MODULE/`` at any depth."""
    base = Path(run) / "results" / module
    top = base / "status.json"
    if top.is_file():
        return [top]
    return sorted(path for path in base.rglob("*.json") if path.is_file() and is_status_name(path.name))


def declared_status_files(run: Path, module: str, release: Path, parameters: dict) -> list[Path]:
    """Resolve a module's published status products from its frozen manifest."""
    from control.modules import describe
    from control.product_bindings import condition_matches
    from lib.feature_products import declared_products, name_ok

    if not name_ok(module):
        return []
    directory = release / "modules" / module
    manifest = directory / "module.yaml"
    if not manifest.resolve().is_relative_to(release.resolve()) or not manifest.is_file():
        return []
    base = (run / "results" / module).resolve()
    if not base.is_relative_to(run.resolve()):
        return []
    try:
        products = declared_products(describe(directory), include_unrouted=True)
        files = set()
        for spec in products.values():
            if spec["type"] != "status@1":
                continue
            if "when" in spec and not condition_matches(spec["when"], lambda _: parameters, module):
                continue
            for relative in spec["files"].values():
                path = (base / relative).resolve()
                if path.is_relative_to(base) and path.is_file():
                    files.add(path)
        return sorted(files)
    except (KeyError, OSError, TypeError, ValueError):
        # Older or unreadable declarations cannot establish an observed state.
        return []


def feature_receipts(run: Path, module: str, release: Path) -> set[Path]:
    """The receipts of a module's declared feature tables. They describe a published table, not a
    sample or job, so they are not counted among the module's states."""
    from control.modules import describe
    from lib.feature_products import FEATURE_TYPE, declared_products, name_ok

    if not name_ok(module):
        return set()
    directory = release / "modules" / module
    manifest = directory / "module.yaml"
    if not manifest.resolve().is_relative_to(release.resolve()) or not manifest.is_file():
        return set()
    base = (run / "results" / module).resolve()
    try:
        products = declared_products(describe(directory), include_unrouted=True)
        return {
            (base / spec["status"]).resolve() for spec in products.values() if spec["type"] == FEATURE_TYPE
        }
    except (KeyError, OSError, TypeError, ValueError):
        return set()


def module_states(run: Path, modules: list[str], *, effective=None, release=None) -> dict[str, str]:
    configured_modules = (effective or {}).get("modules", {})
    states = {}
    for name in modules:
        files = status_files(run, name)
        if release is not None and len(files) > 1:
            receipts = feature_receipts(run, name, release)
            # Keep the receipts when they are all there is: they still say what the module published.
            files = [path for path in files if path.resolve() not in receipts] or files
        if not files and release is not None:
            module_config = configured_modules.get(name)
            parameters = module_config.get("parameters") if isinstance(module_config, dict) else None
            files = declared_status_files(run, name, release, parameters)
        states[name] = summarize_states(files)
    return states


def effective_config(run: Path, attempt: dict | None) -> dict | None:
    if attempt is None:
        return None
    directory = Path(run) / "provenance/attempts" / str(attempt["attempt"])
    return read_json(directory / "effective-config.json")


def latest_effective_config(run: Path) -> dict | None:
    """The effective configuration the run's latest attempt recorded; None when there is none."""
    attempts = list_attempts(run, inspect_guard(run))
    return effective_config(run, attempts[-1] if attempts else None)


def selected_modules(run: Path, attempt: dict | None) -> list[str]:
    effective = effective_config(run, attempt)
    if effective and isinstance(effective.get("modules"), dict):
        return sorted(n for n, m in effective["modules"].items() if isinstance(m, dict) and m.get("enabled"))
    record = read_json(Path(run) / "provenance/run.json") or {}
    return sorted((record.get("scientific_identity") or {}).get("modules", {}))


def check_release(attempt: dict | None) -> dict:
    from control.release import verify_release

    path = attempt.get("release") if attempt else None
    if not path:
        return {"path": None, "state": "unknown"}
    if not Path(path).is_dir():
        return {"path": path, "state": "missing"}
    try:
        verify_release(path)
    except (IdentityError, OSError, ValueError) as exc:
        return {"path": path, "state": "not_verified", "detail": str(exc)}
    return {"path": path, "state": "verified"}


def check_snapshot(path: str | None) -> dict:
    from control.snapshot import verify_configuration

    if not path:
        return {"path": None, "state": "unknown"}
    try:
        verify_configuration(path)
    except (IdentityError, OSError, ValueError) as exc:
        return {"path": path, "state": "not_verified", "detail": str(exc)}
    return {"path": path, "state": "verified"}


def recorded_samples(effective: dict) -> dict:
    path = effective.get("samples")
    if not path or not Path(path).is_file():
        return {}
    with Path(path).open(newline="") as handle:
        return {row["sample"]: row for row in csv.DictReader(handle, delimiter="\t")}


def config_drift(run: Path, attempt: dict | None, config: Path | None, repo: Path) -> dict:
    """Compare an editable configuration with the effective configuration the latest attempt recorded."""
    if config is None or attempt is None:
        return {"checked": False}
    from control.config import ConfigError, load_context

    effective = effective_config(run, attempt)
    if effective is None:
        return {"checked": False, "reason": "no recorded effective configuration"}
    try:
        ctx = load_context(config, repo)
    except (ConfigError, OSError, ValueError) as exc:
        return {"checked": False, "reason": str(exc)}
    current = json.loads(json.dumps(ctx.config))
    changed = [key for key in COMPARED if current.get(key) != effective.get(key)]
    if recorded_samples(effective) != ctx.sample_rows:
        changed.append("samples")
    from control.append import compare_effective

    added, reasons = compare_effective(effective, ctx)
    return {
        "checked": True,
        "changed": bool(changed),
        "differences": changed,
        "added_modules": [] if reasons else added,
        "newly_enabled": added,
    }


def reuse_summary(run: Path, attempt: dict | None) -> dict | None:
    """The recorded cross-run reuse of an extended run, as the run's own configuration states it."""
    effective = effective_config(run, attempt) or {}
    record = effective.get("reuse")
    if not isinstance(record, dict):
        return None
    entries = [
        {
            "module": item.get("module"),
            "path": item.get("path"),
            "sha256": item.get("sha256"),
            "binds": item.get("binds"),
        }
        for item in record.get("entries", [])
    ]
    return {
        "source_run": record.get("source_run"),
        "source_run_identity": record.get("source_run_identity"),
        "source_attempt": record.get("source_attempt"),
        "source_release": record.get("source_release"),
        "entries": entries,
    }


def situation_of(guard: dict, attempts: list[dict]) -> str:
    """The decision row's starting point, from guard and attempt records only."""
    if guard["present"]:
        if guard["liveness"] == OTHER_HOST and guard.get("scheduler_state") in SCHEDULER_ACTIVE:
            return "running"
        if guard["liveness"] == OTHER_HOST and guard.get("scheduler_state"):
            return "stale_guard"
        return {
            ALIVE: "running",
            DEAD: "stale_guard",
            OTHER_HOST: "guard_other_host",
        }.get(guard["liveness"], "guard_unreadable")
    if not attempts:
        return "not_started"
    latest = attempts[-1]
    if latest["interrupted"]:
        return "interrupted"
    if latest["state"] == "succeeded" and latest.get("until"):
        return "stage_complete"
    return {"succeeded": "succeeded", "failed": "failed"}.get(latest["state"], "unknown")


def phase_of(situation: str, guard: dict) -> str:
    """The public phase (status_schema.PHASES) of a situation."""
    if situation == "guard_other_host":
        return "interrupted" if guard.get("scheduler_state") else "unknown"
    return {"stale_guard": "interrupted", "guard_unreadable": "unknown"}.get(situation, situation)


def controller_job_state(guard: dict, scheduler) -> str | None:
    """Slurm state of a controller recorded on another host, when the scheduler can be asked."""
    owner = guard.get("owner") or {}
    job = str(owner.get("slurm_job_id") or "")
    if guard.get("liveness") != OTHER_HOST or not job:
        return None
    return scheduler([job]).get(job)


REPO = Path(__file__).resolve().parents[3]
NEW_RUN = "  # set a new run.directory first"
TOOL = "python scripts/pipeline.py"
DECISIONS = {
    "not_started": ("{tool} run --config {config}", "no attempt recorded yet"),
    "running": (
        "wait",
        "attempt {attempt} holds the guard (pid {pid}); re-run `{tool} status --run {run}` "
        "later; do not start another run",
    ),
    "failing": (
        "inspect_failures",
        "attempt {attempt} (pid {pid}) is still running but {failed} job(s) already failed "
        "(keep-going lets unrelated jobs continue); read the failed jobs above and decide "
        "whether to let it finish or stop it yourself and `resume` after the fix",
    ),
    "interrupted": (
        "{tool} resume --config {config}{execution}",
        "the latest attempt stopped without finishing (controller killed or its session lost); "
        "resume continues the same run",
    ),
    "stale_guard": (
        "{tool} resume --config {config}{execution}",
        "the guard holder is gone (dead pid on this host, or its Slurm job has ended); resume records "
        "the interruption and continues",
    ),
    "guard_other_host": (
        "verify_on_other_host",
        "guard recorded on {host}; confirm process/Slurm job {slurm} is gone there, "
        "then run `{tool} resume --config {config}{execution}` on that host",
    ),
    "guard_unreadable": (
        "inspect_manually",
        "guard owner record unreadable; see docs/usage/recovery.md",
    ),
    "release_not_verified": (
        "{tool} run --config {config}" + NEW_RUN,
        "the recorded release no longer verifies; do not resume this run",
    ),
    "modules_added": (
        "{tool} add --config {config}{execution}",
        "only newly enabled modules differ ({added}); add runs them in this finished run as a new attempt",
    ),
    "config_changed": (
        "{tool} run --config {config}" + NEW_RUN,
        "configuration differs from the run: {changes}",
    ),
    "failed": (
        "{tool} resume --config {config}{execution}",
        "same identity assumed; if configuration, code or inputs changed since, pass --config to "
        "status to check, or use a new run directory",
    ),
    "stage_complete": (
        "{tool} resume --config {config}{execution}{stage_flag}",
        "the latest attempt stopped on purpose at {until} and everything up to there succeeded; "
        "check those results, then continue the same run",
    ),
    "succeeded": (
        f"results are under {{run}}/results; report at {{run}}/{landing_page()}",
        "latest attempt succeeded; module states are recorded, not scientific acceptance",
    ),
    "unknown": (
        "inspect_manually",
        "attempt records are incomplete; read provenance/attempts",
    ),
}


def effective_rule(report: dict, situation: str) -> str:
    if situation not in {"failed", "interrupted", "succeeded", "stage_complete"}:
        return situation
    if report["identity"]["release"]["state"] in {"missing", "not_verified"}:
        return "release_not_verified"
    drift = report["config_drift"]
    if situation == "succeeded" and drift.get("changed") and drift.get("added_modules"):
        return "modules_added"
    return "config_changed" if drift.get("changed") else situation


def stage_context(report: dict) -> dict:
    """Where a stage stop ended and the --stage flag that continues it (none for the last stage)."""
    from control.config import MODULES
    from control.stages import load_stages, next_stage, until_arguments

    latest = report["attempts"]["latest"] or {}
    until = latest.get("until") or []
    stages = load_stages(Path(__file__).resolve().parents[3], MODULES)
    enabled = list(report["modules"]) or None
    following = next_stage(stages, until, enabled)
    flag = f" --stage {following}" if following and until_arguments(stages, following, enabled) else ""
    return {"until": ", ".join(until) or "-", "stage_flag": flag}


def execution_flags(execution: dict | None) -> str:
    """The options a resume or add needs to run where the latest attempt ran (none without a record)."""
    if execution is None:
        return ""
    flags = [f"--profile {shlex.quote(execution['profile'])}"] if execution["profile"] else []
    flags += [f"--cores {execution['cores']}"] if execution["cores"] is not None else []
    flags += [f"--conda-prefix {shlex.quote(execution['conda_prefix'])}"] if execution["conda_prefix"] else []
    return "".join(f" {flag}" for flag in flags)


def execution_note(execution: dict | None) -> str:
    """What the user must add to a resume or add command by hand; empty when the record is complete."""
    if execution is None:
        return (
            "; the latest attempt did not record how it was started (an earlier release, or Snakemake "
            "started without pipeline.py): pass the --profile (or --cores) the run was started with "
            "again, otherwise it continues on this machine with one core"
        )
    if execution["profile"] and not Path(execution["profile"]).exists():
        return (
            f"; the profile the latest attempt used, {execution['profile']}, no longer exists: pass the "
            "profile this run should use instead"
        )
    return ""


def decide_next(report: dict, situation: str, config: str) -> dict:
    """Explicit decision table; the same rows are documented in docs/usage/recovery.md.

    A resume or add carries the latest attempt's ``--profile``, ``--cores`` and ``--conda-prefix``:
    without them ``pipeline.py`` runs with one local core, on whatever host the user is on."""
    owner = report["guard"].get("owner") or {}
    phase = effective_rule(report, situation)
    execution = (report["attempts"]["latest"] or {}).get("execution")
    context = {
        "tool": TOOL,
        "config": shlex.quote(config),
        "run": report["run"],
        "attempt": owner.get("attempt"),
        "pid": owner.get("pid"),
        "host": owner.get("hostname"),
        "slurm": owner.get("slurm_job_id"),
        "changes": ", ".join(report["config_drift"].get("differences", [])),
        "added": ", ".join(report["config_drift"].get("added_modules", [])),
        "failed": len(report["failed_jobs"]),
        "execution": execution_flags(execution),
        **stage_context(report),
    }
    command, why = DECISIONS[phase]
    command = command.format(**context)
    return {
        "rule": phase,
        "command": command,
        "read_only": not computes(command),
        "why": why.format(**context) + (execution_note(execution) if phase in CONTINUING_RULES else ""),
    }


COMPUTING = ("run", "resume", "add", "extend", "prepare", "recover", "lock", "upgrade")


def computes(command: str) -> bool:
    """True for a NEXT command that starts computation or changes the run or project."""
    words = command[len(TOOL) :].split() if command.startswith(TOOL) else []
    return bool(words) and words[0] in COMPUTING


RESUME_RULES = {"failed", "interrupted", "stale_guard", "stage_complete"}
CONTINUING_RULES = RESUME_RULES | {"modules_added"}  # NEXT continues this run: resume or add


def code_digest(files: dict[str, str]) -> str:
    """The ``code`` part of the scientific identity from relative path -> file hash."""
    from control.identity import digest
    from control.release import EXECUTION_ROOTS

    return digest({path: sha for path, sha in files.items() if path.split("/", 1)[0] in EXECUTION_ROOTS})


def checkout_changed(run: Path, release: str | None, repo: Path) -> bool:
    """True only when this checkout's code differs from the run's and the frozen release matches the run.

    Anything that cannot be read (an older run without a recorded code identity, an unreadable release
    manifest, a checkout ``source_files`` refuses) gives False: no claim without evidence.
    """
    from control.identity import file_hash
    from control.release import source_files

    recorded = ((read_json(Path(run) / "provenance/run.json") or {}).get("scientific_identity") or {}).get(
        "code"
    )
    manifest = read_json(Path(release) / "release.json") if release else None
    if not recorded or not manifest or not isinstance(manifest.get("files"), dict):
        return False
    if code_digest(manifest["files"]) != recorded:
        return False
    try:
        files = {str(p.relative_to(repo)): file_hash(p) for p in source_files(repo, execution_only=True)}
    except (IdentityError, OSError, ValueError):
        return False
    return code_digest(files) != recorded


def methods_command(run: str) -> str:
    """`methods` defaults to PROJECT/methods/RUN_NAME only for a run under PROJECT/runs/; else --output."""
    output = "" if Path(run).parent.name == "runs" else " --output DIR"
    return f"{TOOL} methods --run {shlex.quote(str(run))}{output}"


def suggest(report: dict, situation: str, config: str, changed_checkout: Callable[[], bool]) -> list[dict]:
    """At most two optional steps beside ``next``; none when ``next`` says wait, stop or ask.

    Rules only name ``pipeline.py`` commands that exist. ``changed_checkout`` is called only when its
    answer matters, because it hashes the checkout's execution files.
    """
    rule = report["next"]["rule"]
    if rule in QUIET_NEXT_RULES:  # `next` says wait, stop or ask the user
        return []
    found = []
    if rule == "succeeded":
        found.append(
            {
                "rule": "methods_draft",
                "command": methods_command(report["run"]),
                "read_only": False,
                "why": "the run finished; methods writes a methods draft, software table and citations "
                "from its records into a methods directory (an earlier draft there is overwritten)",
            }
        )
    newly = report["config_drift"].get("newly_enabled") or []
    others = ", ".join(report["config_drift"].get("differences", []))
    if rule == "config_changed" and situation == "succeeded" and newly:
        found.append(
            {
                "rule": "extend_reuse",
                "command": f"{TOOL} extend --from-run {shlex.quote(report['run'])} --config "
                f"{shlex.quote(config)} --output NEW.yaml --run NEW_RUN --dry-run",
                "read_only": True,
                "why": f"the configuration enables {', '.join(newly)} beyond this finished run and changes "
                f"more ({others}), so NEXT starts a new run; "
                "extend starts that new run reusing this run's verified products where they still apply. "
                "--dry-run writes nothing and lists what would be reused; NEW.yaml (outside the "
                "repository and both runs) and NEW_RUN are for the user to choose",
            }
        )
    release = report["identity"]["release"]
    command = report["next"]["command"]
    if (
        rule in RESUME_RULES
        and command.startswith(f"{TOOL} resume ")
        and release["state"] == "verified"
        and changed_checkout()
    ):
        frozen = "python " + shlex.quote(str(Path(release["path"]) / "scripts/pipeline.py"))
        found.append(
            {
                "rule": "resume_frozen_release",
                "command": frozen + command[len(TOOL) :],
                "read_only": False,
                "why": "this checkout's workflow code differs from the code the run started with, so NEXT "
                "from this checkout would refuse with IDN002; the same resume started from the run's "
                "frozen release keeps the original code and continues the same run",
            }
        )
    return found[:SUGGESTION_LIMIT]


def build_report(
    run: Path,
    config: Path | None = None,
    repo: Path | None = None,
    host: str | None = None,
    scheduler: Callable[[list[str]], dict[str, str]] | None = None,
) -> dict:
    """The ``virostack.status/1`` report (docs/usage/status-schema.md); reads, never writes.

    ``scheduler`` maps Slurm job ids to states; the default asks ``sacct`` (read-only) when installed.
    """
    run = Path(run).resolve()
    if not run.is_dir():
        raise IdentityError(f"Not a run directory: {run}", code="IDN001")
    scheduler = scheduler or query_sacct
    guard = inspect_guard(run, host)
    if guard.get("liveness") == OTHER_HOST:
        guard["scheduler_state"] = controller_job_state(guard, scheduler)
    attempts = list_attempts(run, guard)
    latest = attempts[-1] if attempts else None
    log = find_snakemake_log(run, latest["started"]) if latest else None
    progress, running, submitted = read_log(log)
    record = read_json(run / "provenance/run.json") or {}
    situation = situation_of(guard, attempts)
    failed = failed_jobs(run, latest, submitted, scheduler)
    if situation == "running" and failed:
        situation = "failing"
    phase = phase_of(situation, guard)
    release = check_release(latest)
    report = {
        "schema": SCHEMA,
        "generated": now(),
        "run": str(run),
        "phase": phase,
        "brief": "",
        "next": {},
        "suggestions": [],
        "progress": progress,
        "running_jobs": running,
        "failed_jobs": failed,
        "timing": timing(latest, progress, phase in ACTIVE_PHASES),
        "guard": guard,
        "attempts": {"count": len(attempts), "latest": latest, "all": attempts},
        "modules": module_states(
            run,
            selected_modules(run, latest),
            effective=effective_config(run, latest),
            release=Path(release["path"]) if release["state"] == "verified" else None,
        ),
        "identity": {
            "project": (record.get("scientific_identity") or {}).get("project_id"),
            "created": record.get("created"),
            "release": release,
            "config_snapshot": check_snapshot(config_snapshot(log)),
        },
        "config_drift": config_drift(run, latest, config, repo or REPO),
        "reuse": reuse_summary(run, latest),
        "controller": controller_summary(run),
        "accepted_stages": accepted_stage_records(run),
    }
    report["next"] = decide_next(report, situation, str(config) if config else "CONFIG")
    report["brief"] = brief_line(report)
    report["suggestions"] = suggest(
        report,
        situation,
        str(config) if config else "CONFIG",
        lambda: checkout_changed(run, report["identity"]["release"]["path"], repo or REPO),
    )
    return report


def controller_summary(run: Path) -> dict | None:
    """The last detached start (pid, host, log), when ``run --detach`` was used."""
    from control.detach import read_controller

    return read_controller(run)


def accepted_stage_records(run: Path) -> list[dict]:
    """Stage acceptance records under ``RUN/stages`` (``scripts/acceptance.py --stage``)."""
    from control.stage_acceptance import accepted_stages

    return accepted_stages(run)


def recover_stale_guard(
    run: Path,
    host: str | None = None,
    scheduler: Callable[[list[str]], dict[str, str]] | None = None,
) -> Path | None:
    """Record and clear a stale guard; None when no guard is held.

    Stale means: recorded on this host with a dead pid, or recorded on another host (a controller
    submitted with sbatch) whose Slurm job the scheduler reports as ended. A live pid, an active
    or unknown Slurm job, or an unreadable owner is refused: the old writer may still be there.
    """
    run = Path(run).resolve()
    guard = inspect_guard(run, host)
    if not guard["present"]:
        return None
    criterion = "recorded host equals this host and recorded pid is not alive"
    if guard["liveness"] == OTHER_HOST:
        state = controller_job_state(guard, scheduler or query_sacct)
        if not state or state in SCHEDULER_ACTIVE:
            raise IdentityError(refusal(guard), code="IDN005")
        criterion = f"controller Slurm job {guard['owner']['slurm_job_id']} on another host is {state}"
    elif guard["liveness"] != DEAD:
        raise IdentityError(refusal(guard), code="IDN005")
    owner = guard["owner"]
    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    event = run / "provenance/guard-releases" / f"{stamp}-{uuid.uuid4().hex[:8]}.json"
    atomic_json(
        event,
        {
            "schema_version": SCHEMA_VERSION,
            "released": now(),
            "released_by": getpass.getuser(),
            "released_on": guard["checked_on"],
            "owner": owner,
            "criterion": criterion,
        },
    )
    close_attempt(run, owner, event)
    return event


def orphaned_jobs(
    run: Path, scheduler: Callable[[list[str]], dict[str, str]] | None = None
) -> tuple[list[str], list[str]]:
    """(active, unverified) Slurm ids submitted by an interrupted latest attempt.

    A controller killed at its wall-time limit leaves its submitted jobs running; resubmitting them
    would let two jobs write the same outputs. Only an interrupted attempt is checked, with the
    ids of every Snakemake log it wrote. Ids the scheduler gives no state for are unverified.
    """
    run = Path(run).resolve()
    attempts = list_attempts(run, inspect_guard(run))
    if not attempts or not attempts[-1]["interrupted"]:
        return [], []
    ids = sorted(
        {
            str(job["scheduler_job_id"])
            for log in snakemake_logs_since(run, attempts[-1]["started"])
            for job in read_log(log)[2].values()
            if job.get("scheduler_job_id")
        }
    )
    if not ids:
        return [], []
    states = (scheduler or query_sacct)(ids)
    active = sorted(job for job in ids if states.get(job) in SCHEDULER_ACTIVE)
    unverified = sorted(job for job in ids if job not in states)
    return active, unverified


def refusal(guard: dict) -> str:
    if guard["liveness"] == ALIVE:
        return f"Refusing: writer pid {guard['owner']['pid']} is alive on this host; wait for it"
    if guard["liveness"] == OTHER_HOST:
        host = guard["owner"]["hostname"]
        return (
            f"Refusing: guard was recorded on {host}, not {guard['checked_on']}; verify the process or "
            f"Slurm job there and run resume on that host"
        )
    return "Refusing: guard owner record is unreadable; follow docs/usage/recovery.md manually"


def close_attempt(run: Path, owner: dict, event: Path) -> None:
    attempt = owner.get("attempt")
    path = run / "provenance/attempts" / str(attempt) / "record.json"
    record = read_json(path)
    if record is not None and record.get("state") == "running":
        finish_attempt(run, attempt, "failed")
        atomic_json(path, {**read_json(path), "interrupted": True, "guard_release": event.name})
        return
    (run / ".writer/owner.json").unlink()
    (run / ".writer").rmdir()


def render_text(report: dict) -> str:
    """Human-readable report: ``NEXT:``, then zero to two ``SUGGEST:`` lines, end it."""
    identity = report["identity"]
    attempts = report["attempts"]
    lines = [
        f"Run: {report['run']}",
        f"Phase: {report['phase']}",
        *render_progress(report),
        f"Project: {identity['project']}  created: {identity['created']}",
        f"Release: {identity['release']['state']}  {identity['release']['path']}",
        "Config snapshot: {state}  {path}".format(**identity["config_snapshot"]),
        f"Attempts: {attempts['count']}",
    ]
    lines += [
        f"  {item['attempt']}  {item['state']}  {item['started']} -> {item['ended']}"
        + (f"  appended: {', '.join(item['appended_modules'])}" if item.get("appended_modules") else "")
        for item in attempts["all"]
    ]
    lines += render_guard(report["guard"])
    lines += render_failures(report["failed_jobs"])
    lines += ["Modules:"] + [f"  {name}: {state}" for name, state in report["modules"].items()]
    lines += render_accepted(report.get("accepted_stages") or [])
    lines += render_reuse(report.get("reuse"))
    lines += render_controller(report.get("controller"))
    lines += [f"Config check: {report['config_drift']}"]
    ask = "" if report["next"]["read_only"] else "  # not read-only, ask the user first"
    lines += [
        f"Why: {report['next']['why']}",
        f"NEXT: {report['next']['command']}{ask}",
    ]
    lines += [render_suggestion(item) for item in report["suggestions"]]
    return "\n".join(lines)


def render_suggestion(item: dict) -> str:
    """One ``SUGGEST:`` line; the comment keeps the command copyable."""
    kind = "read-only" if item["read_only"] else "not read-only, ask the user first"
    return f"SUGGEST: {item['command']}  # {kind}; {item['why']}"


def render_progress(report: dict) -> list[str]:
    progress = report["progress"]
    if progress["total"] is None:
        lines = ["Progress: unknown (no Snakemake progress for the latest attempt yet)"]
    else:
        lines = [f"Progress: {progress['done']}/{progress['total']} steps ({progress['percent']}%)"]
        lines += [
            f"  {item['rule']}: {item['done']}/{item['total']}"
            for item in progress["by_rule"]
            if item["done"] < item["total"]
        ]
    times = report["timing"]
    eta = times["eta_seconds"]
    lines.append(
        f"Elapsed: {format_duration(times['elapsed_seconds'])}"
        + (f"  ETA: ~{format_duration(eta)} (linear estimate)" if eta is not None else "")
    )
    running = report["running_jobs"]
    active = report["phase"] in ACTIVE_PHASES
    if active or running["count"]:
        lines.append(f"{'Running jobs' if active else 'Jobs in flight when it stopped'}: {running['count']}")
        for job in running["jobs"][:10]:
            wildcards = ",".join(f"{key}={value}" for key, value in job["wildcards"].items())
            scheduler = f"  slurm {job['scheduler_job_id']}" if job["scheduler_job_id"] else ""
            lines.append(f"  {job['rule']} {wildcards}  since {job['since']}{scheduler}")
    return lines


def render_controller(controller: dict | None) -> list[str]:
    if not controller:
        return []
    return [
        f"Detached controller: pid {controller.get('pid')} on {controller.get('host')}, "
        f"log {controller.get('log')}"
    ]


def render_accepted(records: list[dict]) -> list[str]:
    if not records:
        return []
    return ["Accepted stages:"] + [
        f"  {item['stage']}: {item['accepted_at'] or '?'} by {item['accepted_by'] or '?'}  {item['record']}"
        for item in records
    ]


def render_reuse(reuse: dict | None) -> list[str]:
    if not reuse:
        return []
    identity = str(reuse["source_run_identity"])[:12]
    lines = [
        f"Reused inputs from run {reuse['source_run']} (identity {identity}, "
        f"attempt {reuse['source_attempt']}, release {reuse['source_release']}):"
    ]
    for item in reuse["entries"]:
        lines.append(f"  {item['module']}: {item['path']}  sha256 {str(item['sha256'])[:12]}")
    return lines


def render_guard(guard: dict) -> list[str]:
    if not guard["present"]:
        return ["Writer guard: none"]
    owner = guard.get("owner") or {}
    lines = [
        f"Writer guard: held, liveness={guard['liveness']}",
        f"  attempt={owner.get('attempt')} host={owner.get('hostname')} pid={owner.get('pid')} "
        f"slurm_job={owner.get('slurm_job_id')} since={owner.get('started')}",
    ]
    if "scheduler_state" in guard:
        lines.append(f"  controller job state: {guard['scheduler_state'] or 'unknown (no sacct answer)'}")
    return lines


def render_failures(jobs: list[dict]) -> list[str]:
    if not jobs:
        return ["Failed jobs: none found in the latest attempt's Snakemake log"]
    lines = [f"Failed jobs: {len(jobs)}"]
    for job in jobs:
        scheduler = f" slurm={job['scheduler_job_id']}" if job["scheduler_job_id"] else ""
        lines.append(f"  rule {job['rule']} jobid={job['jobid']} wildcards={job['wildcards']}{scheduler}")
        lines.append(f"    exit class: {job['exit_class']}  evidence: {job['exit_evidence']}")
        for relative, tail in job["log_tails"].items():
            lines.append(f"    log {relative}" + ("" if tail is not None else "  (file not found)"))
            lines += [f"      | {line}" for line in tail or []]
        lines.append(f"    HINT: {job['hint']}")
    return lines
