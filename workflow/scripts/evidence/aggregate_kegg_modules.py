"""Compatibility entry for the module-owned data writer."""

import sys
from pathlib import Path
from runpy import run_path

source = Path(__file__).resolve().parents[3] / "modules/functional_summary/scripts/aggregate_kegg_modules.py"
sys.path.insert(0, str(source.parent))
namespace = run_path(str(source), run_name=__name__)
globals().update({key: value for key, value in namespace.items() if not key.startswith("_")})
