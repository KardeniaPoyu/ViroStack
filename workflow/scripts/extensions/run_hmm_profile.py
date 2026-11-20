"""Compatibility entry for the module-owned implementation."""

from pathlib import Path
from runpy import run_path

source = Path(__file__).resolve().parents[3] / "modules/functional_annotation/scripts/run_hmm_profile.py"
namespace = run_path(str(source), run_name=__name__)
globals().update({key: value for key, value in namespace.items() if not key.startswith("_")})
