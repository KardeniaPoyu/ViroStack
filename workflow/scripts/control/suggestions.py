"""``SUGGEST:`` items for ``check`` and ``plan`` (same shape as the ``suggestions`` of ``status``).

At most two; every command exists. ``check`` puts them into its JSON (stdout) and prints them as text on
stderr; ``plan`` prints them on stderr after Snakemake's output. Read-only items may be run by an
assistant directly; anything else is offered to the user as a question first.
"""

from __future__ import annotations

from pathlib import Path

TOOL = "python scripts/pipeline.py"
LIMIT = 2


def project_suggestions(command: str, source: Path, ok: bool, locked: bool) -> list[dict]:
    found = []
    if not locked:
        found.append(
            {
                "rule": "project_lock",
                "command": f"{TOOL} lock --config {source}",
                "read_only": False,
                "why": "the project has no lock, so pulling a newer checkout changes the code its new runs use; "
                "lock writes PROJECT/virostack.lock pinning this checkout's frozen release",
            }
        )
    if command == "check" and ok:
        found.append(
            {
                "rule": "plan_preview",
                "command": f"{TOOL} plan --config {source}",
                "read_only": True,
                "why": "check found nothing missing; plan lists every job and command without running anything",
            }
        )
    if command == "plan" and ok:
        found.append(
            {
                "rule": "start_run",
                "command": f"{TOOL} run --config {source}",
                "read_only": False,
                "why": "the plan above is what a run would execute; run starts it (jobs, compute, results)",
            }
        )
    return found[:LIMIT]
