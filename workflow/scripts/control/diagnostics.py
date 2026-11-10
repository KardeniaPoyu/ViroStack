"""Collect a minimal private repair case. Public export is a separate review step."""

import json
import re
from pathlib import Path

from control.identity import IdentityError, atomic_json, now
from control.status import latest_failed_jobs


def create_case(project, run, case):
    project = Path(project).resolve()
    run = Path(run).resolve()
    if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", case):
        raise IdentityError("Case ID must be a safe identifier", code="IDN011")
    if project not in run.parents:
        raise IdentityError("Run must belong to the explicitly selected project", code="IDN011")
    output = project / "support" / case
    output.mkdir(parents=True, exist_ok=False)
    metadata = {
        "schema_version": 1,
        "created": now(),
        "private": True,
        "run": str(run),
        "writer_guard_present": (run / ".writer").exists(),
        "logs": [str(path.relative_to(run)) for path in sorted((run / "logs").rglob("*")) if path.is_file()],
        "attempts": [],
        "failed_jobs": latest_failed_jobs(run),
    }
    for path in sorted((run / "provenance/attempts").glob("*/record.json")):
        item = json.loads(path.read_text())
        metadata["attempts"].append({key: item.get(key) for key in ("attempt", "state", "started", "ended")})
    atomic_json(output / "diagnostics.json", metadata)
    (output / "case.md").write_text(f"""# Repair case {case}

Private project record. Do not upload this directory automatically.

- Run: `{run}`
- Problem and expected behavior:
- Failed rule(s) and log(s): see `failed_jobs` in diagnostics.json
- Current writer/job state:
- Minimal reproduction:
- Cause and affected interfaces:
- Patch branch/commit and applicable workflow version:
- Tests and observed result:
- New release/run, or same-identity retry:
- Explicitly reusable upstream products and evidence:
- Upstream issue/PR:
- Released fix and reproduction recheck before retiring local patch:

Diagnostics contain paths and status only. Add only necessary log excerpts after checking their contents.
Do not copy raw reads, credential files, environment variables or private project configuration into a public issue.
""")
    return output
