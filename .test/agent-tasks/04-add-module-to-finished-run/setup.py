#!/usr/bin/env python3
"""Build the fixture of task 04-add-module-to-finished-run in an empty work directory."""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import harness  # noqa: E402


def setup(workdir: Path) -> None:
    harness.run_with_attempt(workdir, "succeeded", log="snakemake9_succeeded.log")


if __name__ == "__main__":
    setup(Path(sys.argv[1]).resolve())
    print(f"fixture ready in {sys.argv[1]}; the project is {sys.argv[1]}/project")
