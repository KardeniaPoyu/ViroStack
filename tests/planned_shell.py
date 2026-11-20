"""Execute a rendered pure-table test job without launching a scientific run."""

import re
import shlex
import subprocess
from pathlib import Path


def execute(planned, rule, directory):
    block = re.search(rf"(?ms)^rule {re.escape(rule)}:\n(?:(?!^rule ).)*?^Shell command: ([^\n]+)$", planned)
    assert block, f"Rule {rule} was not planned"
    command = block.group(1)
    args = shlex.split(command)
    log = Path(args[args.index(">") + 1])
    log.parent.mkdir(parents=True, exist_ok=True)
    result = subprocess.run(
        ["bash", "-c", "set -euo pipefail; " + command],
        cwd=directory,
        capture_output=True,
        text=True,
        timeout=30,
    )
    assert result.returncode == 0, result.stdout + result.stderr + log.read_text()
