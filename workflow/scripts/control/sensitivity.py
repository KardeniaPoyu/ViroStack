"""Compatibility entry for the declared policy comparison API."""

import sys
from pathlib import Path

from control.module_api import load_api

sys.modules[__name__] = load_api(Path(__file__).resolve().parents[3], "sensitivity")
