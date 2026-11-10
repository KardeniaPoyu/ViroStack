"""``--keep-going`` is allowed but never silent: it lets a failure at hour 1 go unnoticed until day 3.

Snakemake with ``keep-going`` finishes every job that does not depend on the failed one. That
is sometimes wanted, but a run whose first job failed early still looks "running" for days
(P22). The controller prints a warning at start and ``status`` reports phase ``failing`` as soon as
any job has failed while the controller is alive.
"""

from __future__ import annotations

from pathlib import Path

import yaml

WARNING = (
    "WARNING: keep-going is on. After a job fails, unrelated jobs keep running and the run only ends "
    "when they finish, which can be days later. Check `python scripts/pipeline.py status --run RUN` "
    "early and often: phase `failing` means a job has already failed."
)


def profile_keeps_going(profile: Path | None) -> bool:
    """True when the profile's config.yaml sets ``keep-going`` (unreadable profiles count as no)."""
    if profile is None:
        return False
    path = Path(profile)
    config = path / "config.yaml" if path.is_dir() else path
    try:
        data = yaml.safe_load(config.read_text())
    except (OSError, yaml.YAMLError):
        return False
    return isinstance(data, dict) and bool(data.get("keep-going"))


def keep_going_requested(flag: bool, profile: Path | None) -> bool:
    return bool(flag) or profile_keeps_going(profile)
