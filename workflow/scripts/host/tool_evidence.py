#!/usr/bin/env python3
"""Collect native iPHoP tool evidence without interpreting unavailable tools as zeros."""

import argparse
import csv
import hashlib
import json
from pathlib import Path
from collect_iphop_tool_evidence import read_wish, read_rafah

FIELDS = [
    "votu",
    "wish_host",
    "wish_log_likelihood",
    "wish_pvalue",
    "wish_rank",
    "rafah_host_genus",
    "rafah_score",
    "rafah_rank",
    "rafah_translated_genus",
]


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def collect(native, record, output, provenance):
    native = Path(native)
    state = json.loads(Path(record).read_text())
    paths = [native / "Wdir/wishparsed.csv", native / "Wdir/rafahparsed.csv"]
    if state.get("status") == "no_viral_sequences":
        wish = {}
        rafah = {}
        status = "no_viral_sequences"
        inputs = []
    elif state.get("status") == "completed":
        if not all(p.is_file() for p in paths):
            raise ValueError("Requested iPHoP tool evidence is missing native WiSH/RaFAH files")
        wish, rafah = read_wish(paths[0]), read_rafah(paths[1])
        status = "computed"
        inputs = [{"path": str(p), "sha256": digest(p)} for p in paths]
    else:
        raise ValueError("iPHoP prediction did not complete")
    with Path(output).open("w", newline="") as h:
        writer = csv.DictWriter(h, delimiter="\t", fieldnames=FIELDS)
        writer.writeheader()
        for virus in sorted(set(wish) | set(rafah)):
            writer.writerow({"votu": virus, **wish.get(virus, {}), **rafah.get(virus, {})})
    Path(provenance).write_text(
        json.dumps(
            {
                "status": status,
                "inputs": inputs,
                "prediction_record_sha256": digest(record),
                "source_helper_sha256": digest(Path(__file__).with_name("collect_iphop_tool_evidence.py")),
            },
            indent=2,
        )
        + "\n"
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--native", required=True)
    p.add_argument("--record", required=True)
    p.add_argument("--output", required=True)
    p.add_argument("--provenance", required=True)
    a = p.parse_args()
    collect(a.native, a.record, a.output, a.provenance)
