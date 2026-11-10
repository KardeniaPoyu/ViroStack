#!/usr/bin/env python3
"""Regenerate docs/usage/errors.md from the control-plane error registry."""

from __future__ import annotations

import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "workflow/scripts"))
from control.errors import render_markdown

TARGET = REPO / "docs/usage/errors.md"


def main() -> int:
    TARGET.write_text(render_markdown())
    print(TARGET)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
