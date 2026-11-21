"""Compatibility entry for the module-owned script."""

from pathlib import Path
from runpy import run_path

_owner = Path(__file__).resolve().parents[3] / "modules/sample_summary/scripts/build.py"
_namespace = run_path(str(_owner), run_name=__name__)
globals().update({name: value for name, value in _namespace.items() if not name.startswith("__")})


def __getattr__(name):
    if name == "CHECKV_CATEGORIES":
        from control.module_hooks import load_hooks

        source = _owner.parents[3] / "modules/viral_quality/scripts/project_sample_features.py"
        return load_hooks(source).CHECKV_CATEGORIES
    raise AttributeError(name)
