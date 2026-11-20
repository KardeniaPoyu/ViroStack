"""Compatibility import for the declared saved-table reader."""

import sys
from pathlib import Path

from lib.declared_python import load_owner

sys.modules[__name__] = load_owner(Path(__file__).resolve().parents[3], __name__)
