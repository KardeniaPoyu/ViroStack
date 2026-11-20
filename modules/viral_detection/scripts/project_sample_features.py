"""Publish counts from saved sources.tsv and public statuses."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "workflow/scripts"))
from lib.categorical_sample_features import publish_counts  # noqa: E402
from lib.states import public_state  # noqa: E402
from lib.tables import read_tsv  # noqa: E402


def support_counts(path: Path) -> tuple[dict[str, int], list[str]]:
    """Counts for ``any``, ``multi_tool`` and each tool seen in ``source_tools``; plus the tools seen."""
    _, rows = read_tsv(path, required=["candidate_id", "source_tools"])
    counts = {"any": len(rows), "multi_tool": 0}
    for row in rows:
        tools = sorted({tool.strip() for tool in row["source_tools"].split(",") if tool.strip()})
        counts["multi_tool"] += len(tools) > 1
        for tool in tools:
            counts[tool] = counts.get(tool, 0) + 1
    return counts, sorted(key for key in counts if key not in ("any", "multi_tool"))


def candidate_support_rows(samples: list[str], tables: list[Path], statuses: list[Path]) -> list[dict]:
    """Long table; a tool selected for the run but supporting no candidate is a real 0."""
    gathered = {}
    for sample, table, path in zip(samples, tables, statuses, strict=True):
        status = json.loads(path.read_text(encoding="utf-8"))
        if not isinstance(status, dict) or "state" not in status:
            raise ValueError(f"{path}: status record without a state")
        counts, seen = support_counts(table)
        gathered[sample] = (public_state(status["state"]), counts, set(seen) | set(status["tools"]))
    tools = sorted(set().union(*(item[2] for item in gathered.values()))) if gathered else []
    rows = []
    for sample, (state, counts, _) in gathered.items():
        for support in ["any", "multi_tool", *tools]:
            rows.append(
                {"sample": sample, "support": support, "candidates": counts.get(support, 0), "state": state}
            )
    return rows


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--samples", type=json.loads, required=True)
    parser.add_argument("--tables", type=Path, nargs="*", required=True)
    parser.add_argument("--statuses", type=Path, nargs="*", required=True)
    parser.add_argument("--outdir", type=Path, required=True)
    args = parser.parse_args()
    rows = candidate_support_rows(args.samples, args.tables, args.statuses)
    publish_counts(
        args.samples,
        rows,
        args.outdir,
        label="support",
        count="candidates",
        inputs=(*args.tables, *args.statuses),
    )


if __name__ == "__main__":
    main()
