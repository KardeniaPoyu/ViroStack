#!/usr/bin/env python3
"""Conformance check for modules added as directories (workflow/scripts/control/modules.py).

    python scripts/module_conformance.py                 # every directory under modules/
    python scripts/module_conformance.py DIR [DIR ...]   # given module directories (for example a draft)

A module must ship module.yaml (name, stage, summary, methods, evidence level), config.yaml, rules.smk
with every rule under its `if CTX.enabled(...)` guard and a log, a benchmark and a pinned environment, every
output wrapped in `ensure()` and every output, log and benchmark path from CTX.result/CTX.work/CTX.log, and
skill.md. A built-in module that lives in a directory ships module.yaml (name, and stage as in
config/stages.yaml) and rules.smk under its guard; its template, methods and evidence stay in their
records. Exit 1 when any module does not conform. scripts/check.py runs it.
"""

from __future__ import annotations

import sys
from pathlib import Path

import yaml

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "workflow/scripts"))
from control.modules import check_module, module_dirs  # noqa: E402


def main(argv: list[str]) -> int:
    from control.config import MODULES
    from control.stages import load_stages

    stages = [name for name, _ in load_stages(REPO, MODULES)]
    directories = [Path(item).resolve() for item in argv] or module_dirs(REPO)
    failed = 0
    for directory in directories:
        problems = check_module(directory, REPO, stages)
        failed += bool(problems)
        print(f"{directory.name}: " + ("conforms" if not problems else "; ".join(problems)))
    if not directories:
        print("no modules under modules/")
    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
