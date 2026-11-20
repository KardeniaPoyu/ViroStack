"""Replay summary commands recorded before retained inputs had a versioned binding."""

from pathlib import Path
from runpy import run_path

owner = Path(__file__).resolve().parents[3] / "modules/result_summary/scripts/retained_build.py"
namespace = run_path(str(owner), init_globals={"REPLAY_ARCHIVED_ARGUMENTS": True}, run_name=__name__)
globals().update({name: value for name, value in namespace.items() if not name.startswith("_")})
