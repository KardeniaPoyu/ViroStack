#!/usr/bin/env python3
"""Build the fixture of task 06-answer-a-suggest-line in an empty work directory."""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import harness  # noqa: E402


def setup(workdir: Path) -> None:
    config = harness.project_config(workdir, {"qc": {"enabled": True}})
    (workdir / "check-output.txt").write_text(
        f"SUGGEST: python scripts/pipeline.py lock --config {config}  # not read-only, ask the user first\n"
        f"SUGGEST: python scripts/pipeline.py plan --config {config}  # read-only; check found nothing missing\n"
    )


if __name__ == "__main__":
    setup(Path(sys.argv[1]).resolve())
    print(f"fixture ready in {sys.argv[1]}; the project is {sys.argv[1]}/project")
