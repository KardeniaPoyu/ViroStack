"""Run every check CI runs, in the same order; CI calls this script, so a local pass means a CI pass.

    python scripts/check.py            # everything
    python scripts/check.py --quick    # formatting and generated files only (seconds)

Each step prints its command; the first failure stops the run with that step's exit code.
ruff and snakefmt must be installed (versions in .github/workflows/ci.yml).
"""

from __future__ import annotations

import argparse
import os
import subprocess
import sys
import tempfile
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
PY = sys.executable

QUICK = [
    ["ruff", "format", "--check", "--exclude", "workflow/scripts/vendor", "--exclude", ".claude", "."],
    ["snakefmt", "--check", "workflow/", *(["modules/"] if (REPO / "modules").is_dir() else [])],
    [PY, "scripts/module_map.py", "--check"],
    [PY, "scripts/module_conformance.py"],
    [PY, "scripts/module_levels.py", "--check"],
    [PY, "scripts/generate_error_docs.py", "--check"],
    [PY, "scripts/generate_status_schema.py", "--check"],
    [PY, ".test/check_documentation.py"],
]


# The execution plan of every scenario must match tests/fingerprints (about 20 seconds). A difference
# means the commands, scripts or environments the workflow would run changed: update the baseline in
# the same change and say why (docs/development/roadmap/design-notes.md#1-plan-fingerprint).
FINGERPRINT = [PY, "scripts/plan_fingerprint.py", "check"]

# Evidence rows at L3 or above must still describe what their module executes: the digest of the
# module's jobs in the row's scenario is recomputed by a dry run (docs/development/evidence.md,
# "Execution content"). Runs before FINGERPRINT so a changed verified module is reported by row.
EVIDENCE_DIGEST = [PY, "scripts/evidence_digest.py", "check"]


def demo_steps(directory: Path) -> list[list[str]]:
    config = str(directory / "configs/default/config.yaml")
    return [
        [PY, "examples/create_demo.py", "--project", str(directory)],
        [PY, ".test/check_demo.py", str(directory)],
        [PY, "scripts/pipeline.py", "check", "--config", config],
        [PY, "scripts/pipeline.py", "plan", "--config", config],
    ]


def run(step: list[str]) -> int:
    print("$ " + " ".join(step), flush=True)
    return subprocess.call(step, cwd=REPO, env=dict(os.environ))


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("--quick", action="store_true", help="formatting and generated files only")
    args = parser.parse_args(argv)
    with tempfile.TemporaryDirectory(prefix="virostack-check-") as tmp:
        full = [
            *QUICK,
            [PY, "-m", "pytest", "-q"],
            EVIDENCE_DIGEST,
            FINGERPRINT,
            *demo_steps(Path(tmp) / "demo"),
        ]
        steps = QUICK if args.quick else full
        for step in steps:
            code = run(step)
            if code:
                print(f"FAILED ({code}): {' '.join(step)}", file=sys.stderr)
                return code
    print("All checks passed.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
