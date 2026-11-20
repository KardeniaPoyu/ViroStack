"""Compatibility entry for a module-owned command."""

from pathlib import Path
from runpy import run_path

source = Path(__file__).resolve().parents[3] / "modules/functional_summary/scripts/summarize.py"
namespace = run_path(str(source), run_name=__name__)
globals().update({name: value for name, value in namespace.items() if not name.startswith("_")})
