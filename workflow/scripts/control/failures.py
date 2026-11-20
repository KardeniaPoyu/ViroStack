"""Failed-job extraction from Snakemake 9 logs, shared by ``status`` and ``diagnose``.

Every failed job gets an ``exit_class`` from the evidence at hand, strongest first: the scheduler
state (``sacct``, or the state the Slurm plugin printed into the error block), then known
messages in the bounded log tails. Without any evidence the class is ``unknown``.
"""

from __future__ import annotations

import os
import re
import shutil
import subprocess
from datetime import datetime
from pathlib import Path
from typing import Callable

TAIL_LINES = 20
TAIL_BYTES = 65536
LINE_LIMIT = 300
BLOCK_START = re.compile(r"^(Error in rule|localrule|rule|checkpoint|localcheckpoint) (\S+):\s*$")
FIELD = re.compile(r"^ {4}(\w+): (.*)$")
LOG_HINT = " (check log file(s) for error details)"
DISK_FULL = re.compile(
    r"Errno 28|No space left on device|R_TempDir|cannot create temp|Disk quota exceeded|EDQUOT",
    re.IGNORECASE,
)
DISK_FULL_HINT = (
    "Disk or TMPDIR is full: run `df -h` on the run directory (jobs write to RUN/work/tmp), free space "
    "or choose a larger filesystem for run.directory, then resume"
)
CONFIG_LINE = re.compile(r"^\s*Config file\(s\): (.+)$", re.MULTILINE)
SLURM_MESSAGE = re.compile(r"SLURM-job '([^']+)' failed.*?SLURM status is: '([A-Z_]+)'")
GENERIC_SLURM_LOG = "logs/scheduler/{job_id}.log"
WATCHDOG_CONFIG_ERRORS = {"Invalid watchdog threshold/interval", "Unsafe watchdog threshold/interval"}
SECRET = re.compile(
    r"((?:password|passwd|token|secret|api[_-]?key|access[_-]?key|credential)s?\b[\"']?\s*[=:]\s*)\S+",
    re.IGNORECASE,
)
AWS_KEY = re.compile(r"\bAKIA[0-9A-Z]{16}\b")
DATA_SUFFIXES = (".fastq", ".fq", ".fasta", ".fa", ".fna", ".faa", ".bam", ".cram", ".sam", ".pod5")

# exit_class -> (scheduler states, log pattern); these patterns apply to all job logs.
EXIT_CLASSES = {
    "oom": (
        {"OUT_OF_MEMORY"},
        re.compile(
            r"out of memory|oom[-_ ]?kill|OUT_OF_MEMORY|MemoryError|std::bad_alloc|"
            r"Cannot allocate memory|exceeded memory|memory limit",
            re.IGNORECASE,
        ),
    ),
    "timeout": ({"TIMEOUT", "DEADLINE"}, re.compile(r"DUE TO TIME LIMIT|\bTIMEOUT\b|time limit")),
    "disk": (set(), DISK_FULL),
    "node_failure": ({"NODE_FAIL", "BOOT_FAIL"}, re.compile(r"\bNODE_FAIL\b")),
    "cancelled": ({"CANCELLED", "PREEMPTED", "REVOKED"}, re.compile(r"\bCANCELLED\b|\bPREEMPTED\b")),
}
HINTS = {
    "oom": "Out of memory: raise mem_mb for rule {rule} in the profile's set-resources, then resume",
    "timeout": "Time limit: raise runtime for rule {rule} in the profile's set-resources, then resume",
    "disk": DISK_FULL_HINT,
    "node_failure": "Node failure is transient: resume",
    "cancelled": "Cancelled or preempted by a user, the site or the scheduler: ask the user before resuming",
    "scheduler_config": (
        "The Slurm job stopped before the rule ran. Correct or unset VIROME_THREAD_WARN, "
        "VIROME_THREAD_STOP and VIROME_THREAD_POLL_SECONDS in the launch environment, "
        "then resume the same run"
    ),
    "tool_error": (
        "The tool reported an error (see log_tails): a wrong input or setting needs a fixed CONFIG and a "
        "new run; a code defect needs `diagnose`"
    ),
    "unknown": "No evidence in the logs: run `diagnose` and ask the user",
}


def split_blocks(text: str, with_line: bool = False) -> list[dict]:
    """Rule blocks (start or error) with their four-space-indented ``key: value`` fields."""
    blocks: list[dict] = []
    current = None
    for number, line in enumerate(text.splitlines()):
        start = BLOCK_START.match(line)
        if start:
            current = {"kind": start.group(1), "rule": start.group(2), "fields": {}}
            if with_line:
                current["line"] = number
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
    message = fields.get("message")
    message = None if message in (None, "", "None") else redact(message[:LINE_LIMIT])
    slurm = SLURM_MESSAGE.search(message or "")
    return {
        "rule": rule,
        "jobid": jobid,
        "wildcards": wildcards,
        "logs": [item for item in logs.split(", ") if item and item != "None"],
        "output": fields.get("output"),
        "message": message,
        "scheduler_job_id": fields.get("external_jobid") or (slurm.group(1) if slurm else None),
        "scheduler_state": slurm.group(2) if slurm else None,
    }


def snakemake_logs_since(run: Path, started: str | None) -> list[Path]:
    """Every Snakemake log written since the attempt started, oldest first."""
    if not started:
        return []
    since = datetime.fromisoformat(started).timestamp() - 5
    logs = (Path(run) / ".snakemake/log").glob("*.snakemake.log")
    return sorted(
        (path for path in logs if path.stat().st_mtime >= since), key=lambda path: path.stat().st_mtime
    )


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


def redact(line: str) -> str:
    """Mask values that look like credentials before a line leaves the run directory."""
    return AWS_KEY.sub("<redacted>", SECRET.sub(r"\1<redacted>", line))


def tail_lines(path: Path, count: int = TAIL_LINES) -> list[str]:
    """The last ``count`` lines (at most TAIL_BYTES read, LINE_LIMIT characters each), redacted."""
    with path.open("rb") as handle:
        handle.seek(0, os.SEEK_END)
        size = handle.tell()
        handle.seek(max(0, size - TAIL_BYTES))
        data = handle.read()
    lines = data.decode("utf-8", errors="replace").splitlines()[-count:]
    return [redact(line[:LINE_LIMIT]) for line in lines]


def is_data_file(path: str) -> bool:
    """Reads, sequences and alignments are research data, never a log to tail."""
    name = path.lower()
    for suffix in (".gz", ".bz2", ".xz", ".zst"):
        name = name.removesuffix(suffix)
    return name.endswith(DATA_SUFFIXES)


def locate_log(run: Path, relative: str, attempt: str | None) -> Path | None:
    run = Path(run).resolve()
    if is_data_file(relative):
        return None
    candidates = [run / relative]
    if attempt and relative.startswith("logs/"):
        candidates.append(run / "provenance/attempts" / attempt / relative)
    inside = [path for path in candidates if path.is_file() and run in path.resolve().parents]
    return inside[0] if inside else None


def classify(job: dict) -> tuple[str, str | None]:
    """(exit_class, the evidence that decided it)."""
    state = job.get("scheduler_state")
    for name, (states, _) in EXIT_CLASSES.items():
        if state in states:
            return name, f"scheduler state {state}"
    log_tails = job["log_tails"]
    job_id = job.get("scheduler_job_id")
    if job_id and job_id.isdigit():
        # The generic adapter emits these exact messages before executing the rule.
        for line in log_tails.get(GENERIC_SLURM_LOG.format(job_id=job_id)) or []:
            if line in WATCHDOG_CONFIG_ERRORS:
                return "scheduler_config", line
    tails = [line for tail in log_tails.values() for line in tail or []]
    lines = [job.get("message") or ""] + tails
    for name, (_, pattern) in EXIT_CLASSES.items():
        hit = next((line for line in lines if pattern.search(line)), None)
        if hit:
            return name, hit.strip()
    written = [line for line in tails if line.strip()]
    if written:
        return "tool_error", written[-1].strip()
    return "unknown", None


def query_sacct(ids: list[str]) -> dict[str, str]:
    """Slurm allocation state per job id; empty without ``sacct`` or on any error. Read-only."""
    numeric = sorted({item for item in ids if item and item.isdigit()})
    executable = shutil.which("sacct")
    if not numeric or not executable:
        return {}
    command = [executable, "--noheader", "--parsable2", "--allocations", "--jobs", ",".join(numeric)]
    command += ["--format", "JobIDRaw,State"]
    try:
        result = subprocess.run(command, capture_output=True, text=True, timeout=15, check=False)
    except (OSError, subprocess.SubprocessError):
        return {}
    states = {}
    for line in result.stdout.splitlines():
        parts = line.split("|")
        words = parts[1].split() if len(parts) >= 2 else []
        if words and parts[0].strip() in numeric:
            states[parts[0].strip()] = words[0].rstrip("+")
    return states


def failed_jobs(
    run: Path,
    attempt: dict | None,
    submitted: dict | None = None,
    scheduler: Callable[[list[str]], dict[str, str]] | None = None,
) -> list[dict]:
    """Failed jobs of one attempt with bounded, redacted tails of their logs and an exit class."""
    log = find_snakemake_log(run, attempt["started"]) if attempt else None
    if log is None:
        return []
    jobs = parse_failed_jobs(log.read_text(encoding="utf-8", errors="replace"))
    for job in jobs:
        known = (submitted or {}).get(job["jobid"], {})
        job["scheduler_job_id"] = job["scheduler_job_id"] or known.get("scheduler_job_id")
        if known.get("scheduler_log") and known["scheduler_log"] not in job["logs"]:
            job["logs"].append(known["scheduler_log"])
        if job["scheduler_job_id"]:
            generic = GENERIC_SLURM_LOG.format(job_id=job["scheduler_job_id"])
            if generic not in job["logs"] and locate_log(run, generic, attempt["attempt"]):
                job["logs"].append(generic)
    ids = [job["scheduler_job_id"] for job in jobs if job["scheduler_job_id"]]
    states = (scheduler or query_sacct)(ids) if ids else {}
    for job in jobs:
        job["scheduler_state"] = states.get(job["scheduler_job_id"] or "") or job["scheduler_state"]
        job["snakemake_log"] = str(log)
        job["log_tails"] = {}
        for relative in job["logs"]:
            found = locate_log(run, relative, attempt["attempt"])
            job["log_tails"][relative] = tail_lines(found) if found else None
        job["exit_class"], job["exit_evidence"] = classify(job)
        job["hint"] = HINTS[job["exit_class"]].format(rule=job["rule"])
    return jobs
