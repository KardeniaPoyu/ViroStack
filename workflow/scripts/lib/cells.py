"""Read multiple ortholog identifiers from one recorded table cell.

Values may use commas or semicolons and may repeat the `ko:` prefix.
"""

from __future__ import annotations

import re

KO = re.compile(r"(?<![A-Za-z0-9])K\d{5}(?!\d)")


def ko_ids(cell: str | None) -> list[str]:
    """Each KEGG ortholog a cell names, once and sorted; an empty or placeholder cell has none."""
    return sorted(set(KO.findall(cell or "")))
