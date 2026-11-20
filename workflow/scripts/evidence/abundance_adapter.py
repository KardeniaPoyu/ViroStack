"""Compatibility entry for the module-owned script."""

from pathlib import Path as _Path

_owner_path = _Path(__file__).resolve().parents[3] / "modules/functional_summary/scripts/abundance_adapter.py"
exec(compile(_owner_path.read_bytes(), str(_owner_path), "exec"), globals())
