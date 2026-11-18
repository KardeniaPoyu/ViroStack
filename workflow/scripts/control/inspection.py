"""Load the workflow with a configuration the way `check` does, and read what it reported.

`pipeline.py check/plan` and `init --import-layout` (control.layout_import) run Snakemake with
`--list-rules` and VIROME_INSPECT_FILE set. The Snakefile writes the inputs and requirements it saw to
that file, or the registered error that stopped it: with databases missing, RES001 names every database
a selected tool asked for (Context.db collects them while the module rule files are read).
"""

from __future__ import annotations

import json
import os
import shutil
import subprocess
import tempfile
from pathlib import Path
from typing import Any, Callable

from control.config import ConfigError

INSPECT_VARIABLE = "VIROME_INSPECT_FILE"


def snakemake_base(repo: Path, source: Path, directory: Path) -> list[str]:
    """Snakemake with this checkout's Snakefile, one configuration file and a working directory."""
    executable = shutil.which("snakemake")
    if not executable:
        raise ConfigError(
            "Install the pinned controller environment; snakemake is not on PATH", code="CFG003"
        )
    return [
        executable,
        "--snakefile",
        str(Path(repo) / "workflow/Snakefile"),
        "--configfile",
        str(source),
        "--directory",
        str(directory),
        "--runtime-source-cache-path",
        str(Path(directory) / ".snakemake/source-cache"),
    ]


def inspect_workflow(
    command_for: Callable[[Path], list[str]],
) -> tuple[subprocess.CompletedProcess, dict[str, Any] | None]:
    """Run `command_for(TMP) --list-rules` with the inspection file; (result, the file's content or None)."""
    with tempfile.TemporaryDirectory(prefix="virome-inspect-") as tmp:
        metadata = Path(tmp) / "inspection.json"
        env = dict(os.environ, **{INSPECT_VARIABLE: str(metadata)})
        result = subprocess.run(
            command_for(Path(tmp)) + ["--list-rules"], text=True, capture_output=True, env=env
        )
        data = json.loads(metadata.read_text()) if metadata.exists() else None
    return result, data


def required_databases(repo: Path, source: Path) -> tuple[list[str], dict[str, str] | None]:
    """(database ids the selected tools ask for, any other problem as {code, message} or None).

    `source` must point at an empty databases file: the ids are those `check` names in RES001.
    """
    from control.dbguide import NAME_IN_ERROR

    result, data = inspect_workflow(lambda tmp: snakemake_base(repo, source, tmp) + ["--cores", "1"])
    error = (data or {}).get("error")
    if error and error.get("code") == "RES001":
        return list(dict.fromkeys(NAME_IN_ERROR.findall(error["message"]))), None
    if error:
        return [], {"code": str(error.get("code")), "message": str(error.get("message"))}
    if result.returncode:
        return [], {"code": "RUN001", "message": (result.stderr + result.stdout).strip()}
    return [], None
