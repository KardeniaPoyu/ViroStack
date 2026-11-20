#!/usr/bin/env python3
"""Compatibility entry for the module-owned script."""

from pathlib import Path as _Path

_owner_path = _Path(__file__).resolve().parents[3] / "modules/microbial_profiles/scripts/kraken_summary.py"
exec(compile(_owner_path.read_bytes(), str(_owner_path), "exec"), globals())
