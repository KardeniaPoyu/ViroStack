"""Compatibility entry for the saved-array importer."""

import sys
from pathlib import Path
from runpy import run_path

source = Path(__file__).resolve().parents[3] / "modules/crispr/scripts/import_arrays.py"
sys.path.insert(0, str(source.parent))
namespace = run_path(str(source), run_name=__name__)
globals().update({key: value for key, value in namespace.items() if not key.startswith("_")})
