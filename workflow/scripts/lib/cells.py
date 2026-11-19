"""Multi-value table cells, read the same way by every script that reads the same field (audit V45).

A KO cell can name several KEGG orthologs: DRAM-v joins the hits of one gene with commas
(``K00001,K00002``; KOfam without ``--top_hit``, KEGG), eggNOG-mapper writes ``ko:K00001,ko:K00002``,
and the vOTU tables join a vOTU's KOs with ``;``. A composite string is never one KO. Used by
``read_dramv`` (``annotation.tsv``), the KEGG tables and the AMG KO summaries.
"""

from __future__ import annotations

import re

KO = re.compile(r"(?<![A-Za-z0-9])K\d{5}(?!\d)")


def ko_ids(cell: str | None) -> list[str]:
    """Each KEGG ortholog a cell names, once and sorted; an empty or placeholder cell has none."""
    return sorted(set(KO.findall(cell or "")))
