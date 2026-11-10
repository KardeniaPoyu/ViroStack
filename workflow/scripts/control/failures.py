"""Failed-job extraction from Snakemake 9 logs, shared by ``status`` and ``diagnose``."""

from __future__ import annotations

import os
import re
from datetime import datetime
from pathlib import Path

TAIL_LINES = 20
TAIL_BYTES = 65536
LINE_LIMIT = 300
BLOCK_START = re.compile(r"^(Error in rule|localrule|rule|checkpoint|localcheckpoint) (\S+):\s*$")
FIELD = re.compile(r"^ {4}(\w+): (.*)$")
LOG_HINT = " (check log file(s) for error details)"
DISK_FULL = re.compile(r"Errno 28|No space left on device|R_TempDir|cannot create temp", re.IGNORECASE)
DISK_FULL_HINT = (
    "Disk or TMPDIR is full: run `df -h` on the run directory (jobs write to RUN/work/tmp), free space "
    "or choose a larger filesystem for run.directory, then resume"
)
CONFIG_LINE = re.compile(r"^\s*Config file\(s\): (.+)$", re.MULTILINE)


def split_blocks(text: str) -> list[dict]:
    """Rule blocks (start or error) with their four-space-indented ``key: value`` fields."""
    blocks: list[dict] = []
    current = None
    for line in text.splitlines():
        start = BLOCK_START.match(line)
        if start:
            current = {"kind": start.group(1), "rule": start.group(2), "fields": {}}
            blocks.append(current)
            continue
        field = FIELD.match(line)
        if current is not None and field:
            current["fields"][field.group(1)] = current["fields"].get(field.group(1), field.group(2).strip())
        elif line and not line.startswith(" "):
            current = None
    return blocks


def parse_failed_jobs(text: str) -> list[dict]:
    """Failed rules; wildcards come from the matching start block with the same job id."""
    wildcards: dict[tuple[str, str], dict] = {}
    failed: dict[tuple[str, str], dict] = {}
    for block in split_blocks(text):
        fields = block["fields"]
        key = (block["rule"], fields.get("jobid", ""))
        if block["kind"] == "Error in rule":
            failed[key] = failed.get(key, fields)
        elif "wildcards" in fields:
            pairs = fields["wildcards"].split(", ")
            wildcards[key] = dict(pair.split("=", 1) for pair in pairs if "=" in pair)
    return [
        describe_job(rule, jobid, fields, wildcards.get((rule, jobid), {}))
        for (rule, jobid), fields in failed.items()
    ]


def describe_job(rule: str, jobid: str, fields: dict, wildcards: dict) -> dict:
    logs = fields.get("log", "").replace(LOG_HINT, "")
    return {
        "rule": rule,
        "jobid": jobid,
        "wildcards": wildcards,
        "logs": [item for item in logs.split(", ") if item and item != "None"],
        "output": fields.get("output"),
        "scheduler_job": fields.get("external_jobid"),
    }


def find_snakemake_log(run: Path, started: str | None) -> Path | None:
    """Newest Snakemake log written since the attempt started."""
    if not started:
        return None
    since = datetime.fromisoformat(started).timestamp() - 5
    logs = (Path(run) / ".snakemake/log").glob("*.snakemake.log")
    candidates = [path for path in logs if path.stat().st_mtime >= since]
    return max(candidates, key=lambda path: path.stat().st_mtime, default=None)


def config_snapshot(log: Path | None) -> str | None:
    """The frozen configuration Snakemake was started with, from the log header."""
    if log is None:
        return None
    head = log.read_text(encoding="utf-8", errors="replace")[:4096]
    found = CONFIG_LINE.search(head)
    return found.group(1).strip() if found else None


def tail_lines(path: Path) -> list[str]:
    with path.open("rb") as handle:
        handle.seek(0, os.SEEK_END)
        size = handle.tell()
        handle.seek(max(0, size - TAIL_BYTES))
        data = handle.read()
    lines = data.decode("utf-8", errors="replace").splitlines()[-TAIL_LINES:]
    return [line[:LINE_LIMIT] for line in lines]


def disk_full(tails: dict) -> bool:
    """True when any bounded log tail shows the tell-tale of a full disk or TMPDIR."""
    return any(DISK_FULL.search(line) for tail in tails.values() for line in tail or [])


def locate_log(run: Path, relative: str, attempt: str | None) -> Path | None:
    run = Path(run).resolve()
    candidates = [run / relative]
    if attempt and relative.startswith("logs/"):
        candidates.append(run / "provenance/attempts" / attempt / relative)
    inside = [path for path in candidates if path.is_file() and run in path.resolve().parents]
    return inside[0] if inside else None


def failed_jobs(run: Path, attempt: dict | None) -> list[dict]:
    """Failed jobs of one attempt with bounded tails of their declared log files."""
    log = find_snakemake_log(run, attempt["started"]) if attempt else None
    if log is None:
        return []
    jobs = parse_failed_jobs(log.read_text(encoding="utf-8", errors="replace"))
    for job in jobs:
        job["snakemake_log"] = str(log)
        job["log_tails"] = {}
        for relative in job["logs"]:
            found = locate_log(run, relative, attempt["attempt"])
            job["log_tails"][relative] = tail_lines(found) if found else None
        job["disk_full"] = disk_full(job["log_tails"])
    return jobs
