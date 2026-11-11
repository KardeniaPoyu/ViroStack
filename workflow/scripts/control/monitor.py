"""The one-line brief summary and the ``--watch`` loop over the read-only status report.

The brief line has a fixed field order (``status_schema.BRIEF_FORMAT``) so that every update a
person or a model posts about a run looks the same.
"""

from __future__ import annotations

import sys
import time
from pathlib import Path
from typing import Callable, TextIO

from control.status_schema import ACTIVE_PHASES

MIN_INTERVAL = 5
DEFAULT_INTERVAL = 60
FAILED_LISTED = 1


def format_duration(seconds: int | None) -> str:
    """``3d04h``, ``2h05m``, ``7m`` or ``40s``; ``-`` when unknown."""
    if seconds is None:
        return "-"
    days, rest = divmod(int(seconds), 86400)
    hours, rest = divmod(rest, 3600)
    minutes, secs = divmod(rest, 60)
    if days:
        return f"{days}d{hours:02d}h"
    if hours:
        return f"{hours}h{minutes:02d}m"
    if minutes:
        return f"{minutes}m"
    return f"{secs}s"


def describe_failure(job: dict) -> str:
    wildcards = ",".join(f"{key}={value}" for key, value in job["wildcards"].items())
    return " ".join(part for part in (job["rule"], wildcards) if part) + f" ({job['exit_class']})"


def brief_line(report: dict) -> str:
    """NAME: PHASE | DONE/TOTAL steps (P%) | running N | failed N[...] | elapsed T | eta ~T | NEXT: X"""
    progress = report["progress"]
    if progress["total"] is None:
        steps = "steps unknown"
    elif report["phase"] == "stage_complete":
        # Snakemake's total still counts jobs --until never schedules; the stage itself is done.
        steps = f"{progress['done']}/{progress['done']} steps (100.0%)"
    else:
        steps = f"{progress['done']}/{progress['total']} steps ({progress['percent']}%)"
    active = report["phase"] in ACTIVE_PHASES
    failed = report["failed_jobs"]
    failures = f"failed {len(failed)}"
    if failed:
        listed = [describe_failure(job) for job in failed[:FAILED_LISTED]]
        more = len(failed) - FAILED_LISTED
        failures += ": " + ", ".join(listed) + (f", +{more} more" if more > 0 else "")
    timing = report["timing"]
    eta = timing["eta_seconds"] if active else None
    parts = [
        f"{Path(report['run']).name}: {report['phase']}",
        steps,
        f"running {report['running_jobs']['count'] if active else 0}",
        failures,
        f"elapsed {format_duration(timing['elapsed_seconds'])}",
        "eta " + ("-" if eta is None else "~" + format_duration(eta)),
        f"NEXT: {report['next']['command']}",
    ]
    return " | ".join(parts)


def watch(
    build: Callable[[], dict],
    interval: int = DEFAULT_INTERVAL,
    out: TextIO = sys.stdout,
    sleep: Callable[[float], None] = time.sleep,
    clock: Callable[[], str] = lambda: time.strftime("%H:%M:%S"),
) -> int:
    """Print the brief line until the run leaves running/failing; 0 if it succeeded, else 1.

    On a terminal the line is rewritten in place; otherwise a new line is printed whenever the
    phase, step count or job counts change, so a log of the watch stays short.
    """
    tty = out.isatty()
    last = None
    while True:
        report = build()
        line = brief_line(report)
        key = (report["phase"], report["progress"]["done"], report["running_jobs"]["count"])
        key += (len(report["failed_jobs"]),)
        if tty:
            out.write(f"\r\x1b[K{clock()} {line}")
        elif key != last:
            out.write(f"{clock()} {line}\n")
        out.flush()
        last = key
        if report["phase"] not in ACTIVE_PHASES:
            if tty:
                out.write("\n")
            out.write(f"Stopped watching: phase {report['phase']}. Why: {report['next']['why']}\n")
            out.flush()
            return 0 if report["phase"] in ("succeeded", "stage_complete") else 1
        sleep(interval)
