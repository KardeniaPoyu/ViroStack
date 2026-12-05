"""Summarize only selected annotation tools; absent tools remain not_run."""

import sys as _owner_sys
from pathlib import Path as _OwnerPath

_SOURCE_CONTEXT = _OwnerPath(__file__).resolve().parents[3] / "workflow/scripts/annotation/summarize.py"
_owner_sys.path.insert(0, str(_SOURCE_CONTEXT.parent))


import argparse, csv, json, sys
from pathlib import Path

sys.path.insert(0, str(_SOURCE_CONTEXT.resolve().parents[1] / "catalogs"))
sys.path.insert(0, str(_SOURCE_CONTEXT.resolve().parent))
from common import table, status
from run_tool import EVIDENCE_FIELDS

TOOLS = ("genomad", "phabox", "imgvr", "eggnog", "dramv")


def summarize(root, selected):
    rows = []
    evidence = []
    for tool in TOOLS:
        if tool not in selected:
            rows.append(dict(tool=tool, state="not_run", records="", native_table=""))
            continue
        record = json.loads((root / tool / "status.json").read_text())
        if record.get("state") not in (
            "completed",
            "no_hits",
            "empty_candidates",
            "succeeded",
            "no_candidates",
        ):
            raise ValueError(f"Unsuccessful {tool} result")
        with (root / tool / "evidence.tsv").open() as h:
            evidence.extend(csv.DictReader(h, delimiter="\t"))
        rows.append(
            dict(
                tool=tool,
                state=record["state"],
                records=record.get("records", 0),
                native_table=str(root / tool / "native.tsv"),
            )
        )
    return rows, evidence


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--root", type=Path, required=True)
    p.add_argument("--selected", nargs="+", required=True)
    a = p.parse_args()
    rows, evidence = summarize(a.root, set(a.selected))
    table(a.root / "manifest.tsv", ["tool", "state", "records", "native_table"], rows)
    table(a.root / "evidence.tsv", EVIDENCE_FIELDS, evidence)
    status(a.root / "status.json", "completed", selected_tools=a.selected, evidence_rows=len(evidence))


if __name__ == "__main__":
    main()
