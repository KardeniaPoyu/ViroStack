"""Progress and running jobs of one attempt, read from Snakemake's own log.

Snakemake writes one log per invocation (``RUN/.snakemake/log/*.snakemake.log``). Everything here
comes from lines Snakemake 9 and its executor plugins print themselves:

* ``Job stats:`` table: how many jobs of each rule this invocation has to run;
* ``N of M steps (P%) done``: Snakemake's own progress counter (M grows after a checkpoint);
* ``rule NAME:`` / ``localrule NAME:`` blocks with ``jobid`` and ``wildcards``: a job started
  (or, on Slurm, was submitted);
* ``Finished jobid: N (Rule: NAME)``: a job finished;
* ``Error in rule NAME:`` with ``jobid``: a job failed;
* ``Job N has been submitted with SLURM jobid S (log: L).`` (Slurm executor plugin) and
  ``Submitted job N with external jobid 'S'.`` (cluster-generic plugin): the scheduler's job id.

The counts cover the jobs this attempt had to run; after ``resume`` that is only what was left.
"""

from __future__ import annotations

import re
from datetime import datetime, timezone
from pathlib import Path

from control.failures import split_blocks

PROGRESS = re.compile(r"^(\d+) of (\d+) steps \([^)]*\) done\s*$")
FINISHED = re.compile(r"^Finished jobid: (\d+) \(Rule: (\S+)\)\s*$")
FINISHED_OLD = re.compile(r"^Finished job (\d+)\.\s*$")
SLURM_SUBMITTED = re.compile(r"^Job (\d+) has been submitted with SLURM jobid (\S+) \(log: (.+)\)\.\s*$")
GENERIC_SUBMITTED = re.compile(
    r"^(?:Submitted|Resuming incomplete) (?:group )?job (\S+) with external jobid '([^']+)'"
)
TIMESTAMP = re.compile(r"^\[(\w{3} \w{3} +\d+ \d\d:\d\d:\d\d \d{4})\]\s*$")
STATS_ROW = re.compile(r"^(\S+)\s+(\d+)\s*$")
MAX_RUNNING_LISTED = 50
ETA_BASIS = "linear estimate: elapsed time / steps done x steps left; jobs differ in length"


def job_stats(lines: list[str]) -> dict[str, int]:
    """The last ``Job stats:`` table: rule -> job count (the ``total`` row is dropped)."""
    tables = [index for index, line in enumerate(lines) if line.strip() == "Job stats:"]
    if not tables:
        return {}
    counts: dict[str, int] = {}
    for line in lines[tables[-1] + 3 :]:
        row = STATS_ROW.match(line.strip())
        if not row:
            break
        if row.group(1) != "total":
            counts[row.group(1)] = int(row.group(2))
    return counts


def started_jobs(text: str) -> dict[str, dict]:
    """Job id -> rule, wildcards, declared logs and the timestamp printed just before the block."""
    stamps: dict[int, str] = {}
    last = None
    for number, line in enumerate(text.splitlines()):
        found = TIMESTAMP.match(line)
        if found:
            last = found.group(1)
        stamps[number] = last
    jobs = {}
    for block in split_blocks(text, with_line=True):
        fields = block["fields"]
        if block["kind"] == "Error in rule" or "jobid" not in fields:
            continue
        pairs = fields.get("wildcards", "").split(", ")
        jobs[fields["jobid"]] = {
            "rule": block["rule"],
            "jobid": fields["jobid"],
            "wildcards": dict(pair.split("=", 1) for pair in pairs if "=" in pair),
            "since": stamps.get(block["line"]),
        }
    return jobs


def submissions(lines: list[str]) -> dict[str, dict]:
    """Snakemake job id -> scheduler job id and, for the Slurm plugin, its log file."""
    found: dict[str, dict] = {}
    for line in lines:
        slurm = SLURM_SUBMITTED.match(line.strip())
        if slurm:
            found[slurm.group(1)] = {"scheduler_job_id": slurm.group(2), "scheduler_log": slurm.group(3)}
            continue
        generic = GENERIC_SUBMITTED.match(line.strip())
        if generic:
            found[generic.group(1)] = {"scheduler_job_id": generic.group(2), "scheduler_log": None}
    return found


def ended_jobs(text: str, lines: list[str]) -> tuple[dict[str, str], set[str]]:
    """(finished job id -> rule, failed job ids)."""
    finished: dict[str, str] = {}
    for line in lines:
        new = FINISHED.match(line.strip())
        if new:
            finished[new.group(1)] = new.group(2)
            continue
        old = FINISHED_OLD.match(line.strip())
        if old:
            finished[old.group(1)] = ""
    failed = {
        block["fields"]["jobid"]
        for block in split_blocks(text)
        if block["kind"] == "Error in rule" and "jobid" in block["fields"]
    }
    return finished, failed


def unknown_progress(log: Path | None = None) -> dict:
    return {
        "source": "none",
        "done": None,
        "total": None,
        "percent": None,
        "by_rule": [],
        "snakemake_log": str(log) if log else None,
    }


def no_running_jobs() -> dict:
    return {"count": 0, "listed": 0, "jobs": []}


def read_log(log: Path | None) -> tuple[dict, dict, dict]:
    """(progress, running_jobs, submissions) from one Snakemake log; unknown when there is none."""
    if log is None:
        return unknown_progress(), no_running_jobs(), {}
    try:
        text = Path(log).read_text(encoding="utf-8", errors="replace")
    except OSError:
        return unknown_progress(log), no_running_jobs(), {}
    lines = text.splitlines()
    stats = job_stats(lines)
    counters = [PROGRESS.match(line.strip()) for line in lines]
    counters = [match for match in counters if match]
    if not stats and not counters:
        return unknown_progress(log), no_running_jobs(), submissions(lines)
    finished, failed = ended_jobs(text, lines)
    started = started_jobs(text)
    for jobid, rule in finished.items():
        if not rule and jobid in started:
            finished[jobid] = started[jobid]["rule"]
    if counters:
        done, total = int(counters[-1].group(1)), int(counters[-1].group(2))
    else:
        done, total = len(finished), sum(stats.values())
    done_by_rule: dict[str, int] = {}
    for rule in finished.values():
        done_by_rule[rule] = done_by_rule.get(rule, 0) + 1
    rules = list(stats) + sorted(set(done_by_rule) - set(stats))
    by_rule = [
        {
            "rule": rule,
            "done": done_by_rule.get(rule, 0),
            "total": max(stats.get(rule, 0), done_by_rule.get(rule, 0)),
        }
        for rule in rules
    ]
    progress = {
        "source": "snakemake_log",
        "done": done,
        "total": total,
        "percent": round(100.0 * done / total, 1) if total else 100.0,
        "by_rule": by_rule,
        "snakemake_log": str(log),
    }
    submitted = submissions(lines)
    running = [
        {**job, **submitted.get(jobid, {"scheduler_job_id": None, "scheduler_log": None})}
        for jobid, job in started.items()
        if jobid not in finished and jobid not in failed
    ]
    listed = running[:MAX_RUNNING_LISTED]
    return progress, {"count": len(running), "listed": len(listed), "jobs": listed}, submitted


def parse_time(value: str | None) -> datetime | None:
    if not value:
        return None
    try:
        parsed = datetime.fromisoformat(value)
    except ValueError:
        return None
    return parsed if parsed.tzinfo else parsed.replace(tzinfo=timezone.utc)


def timing(attempt: dict | None, progress: dict, active: bool, now: datetime | None = None) -> dict:
    """Elapsed time of the latest attempt and, while it runs, a clearly labelled linear ETA."""
    started = parse_time((attempt or {}).get("started"))
    ended = parse_time((attempt or {}).get("ended"))
    result = {
        "started": (attempt or {}).get("started"),
        "ended": (attempt or {}).get("ended"),
        "elapsed_seconds": None,
        "eta_seconds": None,
        "eta_basis": None,
    }
    if started is None:
        return result
    until = ended if ended and not active else (now or datetime.now(timezone.utc))
    elapsed = max(0, int((until - started).total_seconds()))
    result["elapsed_seconds"] = elapsed
    done, total = progress.get("done"), progress.get("total")
    if active and done and total and total > done:
        result["eta_seconds"] = int(elapsed / done * (total - done))
        result["eta_basis"] = ETA_BASIS
    return result
