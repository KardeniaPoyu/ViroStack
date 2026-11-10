"""Read-only run status: identity, attempts, writer guard, failures and the next safe step.

``recover_stale_guard`` is the only function here that writes; ``resume`` calls it, and only a guard whose
recorded host is this host and whose pid is dead is cleared (the interruption is recorded first).
"""

from __future__ import annotations

import csv
import getpass
import json
import os
import socket
import uuid
from datetime import datetime, timezone
from pathlib import Path

from control.failures import DISK_FULL_HINT, config_snapshot, failed_jobs, find_snakemake_log
from control.identity import IdentityError, atomic_json, finish_attempt, now
from lib.states import public_state

SCHEMA_VERSION = 1
ALIVE = "alive"
DEAD = "dead"
OTHER_HOST = "unknown_other_host"
UNREADABLE = "unreadable"
COMPARED = ("assay", "modules", "inputs")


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
                "appended_modules": appended.get("modules", []) if appended else [],
            }
        )
    return sorted(attempts, key=lambda item: str(item["started"]))


def latest_failed_jobs(run: Path) -> list[dict]:
    """Failed jobs of the latest attempt; shared with ``diagnose``."""
    attempts = list_attempts(run, inspect_guard(run))
    return failed_jobs(Path(run), attempts[-1] if attempts else None)


def summarize_states(records: list[Path]) -> str:
    seen: dict[str, int] = {}
    for path in records:
        data = read_json(path)
        try:
            state = public_state(data["state"]) if data else UNREADABLE
        except (KeyError, ValueError):
            state = UNREADABLE
        seen[state] = seen.get(state, 0) + 1
    if not seen:
        return "unknown"
    if len(seen) == 1:
        return next(iter(seen))
    return "mixed: " + ", ".join(f"{name}={count}" for name, count in sorted(seen.items()))


def module_states(run: Path, modules: list[str]) -> dict[str, str]:
    states = {}
    for name in modules:
        records = [Path(run) / "results" / name / "status.json"]
        if not records[0].is_file():
            records = sorted((Path(run) / "results" / name).glob("*/status.json"))
        states[name] = summarize_states(records)
    return states


def effective_config(run: Path, attempt: dict | None) -> dict | None:
    if attempt is None:
        return None
    directory = Path(run) / "provenance/attempts" / str(attempt["attempt"])
    return read_json(directory / "effective-config.json")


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


def phase_of(guard: dict, attempts: list[dict]) -> str:
    """One word for where the run stands, from guard and attempt records only."""
    if guard["present"]:
        return {ALIVE: "running", DEAD: "stale_guard", OTHER_HOST: "guard_other_host"}.get(
            guard["liveness"], "guard_unreadable"
        )
    if not attempts:
        return "not_started"
    state = attempts[-1]["state"]
    return {"succeeded": "succeeded", "failed": "failed", "interrupted": "failed"}.get(state, "unknown")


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
    "stale_guard": (
        "{tool} resume --config {config}",
        "guard holder is a dead process on this host; resume records the interruption and continues",
    ),
    "guard_other_host": (
        "verify_on_other_host",
        "guard recorded on {host}; confirm process/Slurm job {slurm} is gone there, "
        "then run resume on that host",
    ),
    "guard_unreadable": ("inspect_manually", "guard owner record unreadable; see docs/usage/recovery.md"),
    "release_not_verified": (
        "{tool} run --config {config}" + NEW_RUN,
        "the recorded release no longer verifies; do not resume this run",
    ),
    "modules_added": (
        "{tool} add --config {config}",
        "only newly enabled modules differ ({added}); add runs them in this finished run as a new attempt",
    ),
    "config_changed": (
        "{tool} run --config {config}" + NEW_RUN,
        "configuration differs from the run: {changes}",
    ),
    "failed": (
        "{tool} resume --config {config}",
        "same identity assumed; if configuration, code or inputs changed since, pass --config to "
        "status to check, or use a new run directory",
    ),
    "succeeded": (
        "results are under {run}/results; report at {run}/report/index.html",
        "latest attempt succeeded; module states are recorded, not scientific acceptance",
    ),
    "unknown": ("inspect_manually", "attempt records are incomplete; read provenance/attempts"),
}


def effective_phase(report: dict) -> str:
    phase = report["phase"]
    if phase not in {"failed", "succeeded"}:
        return phase
    if report["identity"]["release"]["state"] in {"missing", "not_verified"}:
        return "release_not_verified"
    drift = report["config_drift"]
    if phase == "succeeded" and drift.get("changed") and drift.get("added_modules"):
        return "modules_added"
    return "config_changed" if drift.get("changed") else phase


def decide_next(report: dict, config: str) -> dict:
    """Explicit decision table; the same rows are documented in docs/usage/recovery.md."""
    owner = report["guard"].get("owner") or {}
    phase = effective_phase(report)
    context = {
        "tool": TOOL,
        "config": config,
        "run": report["run"],
        "attempt": owner.get("attempt"),
        "pid": owner.get("pid"),
        "host": owner.get("hostname"),
        "slurm": owner.get("slurm_job_id"),
        "changes": ", ".join(report["config_drift"].get("differences", [])),
        "added": ", ".join(report["config_drift"].get("added_modules", [])),
        "failed": len(report["failed_jobs"]),
    }
    command, why = DECISIONS[phase]
    return {"rule": phase, "command": command.format(**context), "why": why.format(**context)}


def build_report(
    run: Path, config: Path | None = None, repo: Path | None = None, host: str | None = None
) -> dict:
    run = Path(run).resolve()
    if not run.is_dir():
        raise IdentityError(f"Not a run directory: {run}", code="IDN001")
    guard = inspect_guard(run, host)
    attempts = list_attempts(run, guard)
    latest = attempts[-1] if attempts else None
    log = find_snakemake_log(run, latest["started"]) if latest else None
    record = read_json(run / "provenance/run.json") or {}
    modules = selected_modules(run, latest)
    report = {
        "schema_version": SCHEMA_VERSION,
        "run": str(run),
        "phase": phase_of(guard, attempts),
        "identity": {
            "project": (record.get("scientific_identity") or {}).get("project_id"),
            "created": record.get("created"),
            "release": check_release(latest),
            "config_snapshot": check_snapshot(config_snapshot(log)),
        },
        "attempts": {"count": len(attempts), "latest": latest, "all": attempts},
        "guard": guard,
        "failed_jobs": failed_jobs(run, latest),
        "modules": module_states(run, modules),
        "config_drift": config_drift(run, latest, config, repo or Path(__file__).resolve().parents[3]),
        "reuse": reuse_summary(run, latest),
        "controller": controller_summary(run),
    }
    if report["phase"] == "running" and report["failed_jobs"]:
        report["phase"] = "failing"
    report["next"] = decide_next(report, str(config) if config else "CONFIG")
    return report


def controller_summary(run: Path) -> dict | None:
    """The last detached start (pid, host, log), when ``run --detach`` was used."""
    from control.detach import read_controller

    return read_controller(run)


def recover_stale_guard(run: Path, host: str | None = None) -> Path | None:
    """Record and clear a stale guard (recorded host is this host, pid dead); None when no guard is held.

    A live pid, another host or an unreadable owner is refused: we cannot show the old writer is gone.
    """
    run = Path(run).resolve()
    guard = inspect_guard(run, host)
    if not guard["present"]:
        return None
    if guard["liveness"] != DEAD:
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
            "criterion": "recorded host equals this host and recorded pid is not alive",
        },
    )
    close_attempt(run, owner, event)
    return event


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
    """Human-readable report; the last line is always ``NEXT:``."""
    identity = report["identity"]
    attempts = report["attempts"]
    lines = [
        f"Run: {report['run']}",
        f"Phase: {report['phase']}",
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
    lines += render_reuse(report.get("reuse"))
    lines += render_controller(report.get("controller"))
    lines += [f"Config check: {report['config_drift']}"]
    lines += [f"Why: {report['next']['why']}", f"NEXT: {report['next']['command']}"]
    return "\n".join(lines)


def render_controller(controller: dict | None) -> list[str]:
    if not controller:
        return []
    return [
        f"Detached controller: pid {controller.get('pid')} on {controller.get('host')}, "
        f"log {controller.get('log')}"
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
    return [
        f"Writer guard: held, liveness={guard['liveness']}",
        f"  attempt={owner.get('attempt')} host={owner.get('hostname')} pid={owner.get('pid')} "
        f"slurm_job={owner.get('slurm_job_id')} since={owner.get('started')}",
    ]


def render_failures(jobs: list[dict]) -> list[str]:
    if not jobs:
        return ["Failed jobs: none found in the latest attempt's Snakemake log"]
    lines = [f"Failed jobs: {len(jobs)}"]
    for job in jobs:
        lines.append(f"  rule {job['rule']} jobid={job['jobid']} wildcards={job['wildcards']}")
        for relative, tail in job["log_tails"].items():
            lines.append(f"    log {relative}" + ("" if tail is not None else "  (file not found)"))
            lines += [f"      | {line}" for line in tail or []]
        if job.get("disk_full"):
            lines.append(f"    HINT: {DISK_FULL_HINT}")
    return lines
