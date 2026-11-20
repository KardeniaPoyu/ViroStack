"""Compatibility entry for the module-owned script."""

from pathlib import Path
from runpy import run_path

_owner = Path(__file__).resolve().parents[3] / "modules/viral_diversity/scripts/incidence.py"
_namespace = run_path(str(_owner), run_name=__name__)
globals().update({name: value for name, value in _namespace.items() if not name.startswith("__")})
