"""Public result states (docs/usage/results.md) and the single mapping from older internal words."""

from __future__ import annotations

import json
from pathlib import Path

COMPLETED = "completed"
DISABLED = "disabled"
UNAVAILABLE = "unavailable"
EMPTY_CANDIDATES = "empty_candidates"
FILTERED_ALL = "filtered_all"
NO_HITS = "no_hits"
NOT_APPLICABLE = "not_applicable"
FAILED = "failed"
PUBLIC = frozenset(
    {
        COMPLETED,
        DISABLED,
        UNAVAILABLE,
        EMPTY_CANDIDATES,
        FILTERED_ALL,
        NO_HITS,
        NOT_APPLICABLE,
        FAILED,
    }
)

# Older producers write these words; new code reads them only through public_state().
LEGACY = {
    "succeeded": COMPLETED,
    "no_candidates": EMPTY_CANDIDATES,
    "all_filtered": FILTERED_ALL,
    "not_run": DISABLED,
    # The summary view before 2026-11-20 wrote an imported source's state as `provided`: the table was read
    # and checked, so completed; it now writes completed and says `imported` apart (decision B5-D4).
    "provided": COMPLETED,
}


def public_state(value: str) -> str:
    """Translate an upstream ``state`` into the public vocabulary; unknown words are an error."""
    if value in PUBLIC:
        return value
    if value in LEGACY:
        return LEGACY[value]
    raise ValueError(f"Unknown result state: {value!r}")


def read_state(path: Path | str) -> str:
    """Public state recorded in an upstream ``status.json``."""
    record = json.loads(Path(path).read_text(encoding="utf-8"))
    if not isinstance(record, dict) or "state" not in record:
        raise ValueError(f"{path}: status record without a state")
    return public_state(record["state"])


def write_status(path: Path | str, state: str, **details: object) -> None:
    """Write a module ``status.json`` using only public states."""
    if state not in PUBLIC:
        raise ValueError(f"Not a public result state: {state!r}")
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    record = {"output_schema_version": 1, "state": state, **details}
    temporary = path.with_name(f".{path.name}.tmp")
    temporary.write_text(json.dumps(record, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    temporary.replace(path)
