"""Numbers inside sentences."""

from __future__ import annotations

import math
from typing import Sequence


def both(zh: str, en: str) -> dict[str, str]:
    return {"zh": zh, "en": en}


def p(value: float) -> str:
    """``p = 0.012`` or ``p < 0.001``."""
    if not math.isfinite(value):
        return "p = NA"
    if value < 0.001:
        return "p < 0.001"
    return f"p = {value:.3f}" if value < 0.1 else f"p = {value:.2f}"


def some(names: Sequence[str], most: int = 8, zh: bool = True) -> str:
    """Names in a sentence; a long list is cut, with its full length."""
    names = [str(name) for name in names]
    listed = ("、" if zh else ", ").join(names[:most])
    if len(names) <= most:
        return listed
    return f"{listed} 等 {len(names)} 个" if zh else f"{listed} and {len(names) - most} more"
