#!/usr/bin/env python3
"""Regenerate docs/usage/status-schema.md from the status report contract."""

from __future__ import annotations

import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "workflow/scripts"))
from control.status_schema import DOCS_PATH, render_markdown

TARGET = REPO / DOCS_PATH


def main() -> int:
    TARGET.write_text(render_markdown())
    print(TARGET)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
