#!/usr/bin/env python3
"""Collect tool-level WIsH and RaFAH evidence emitted by iPHoP."""

import argparse
import csv
from pathlib import Path


def _reader(handle, path: Path, required):
    """A table without its rank column cannot be ranked: refuse instead of reporting the first row."""
    reader = csv.DictReader(handle)
    missing = [name for name in required if name not in (reader.fieldnames or [])]
    if missing:
        raise ValueError(f"Unexpected iPHoP tool table schema in {path}: missing {missing}")
    return reader


def read_wish(path: Path):
    best = {}
    with path.open(newline="", errors="ignore") as handle:
        for row in _reader(handle, path, ("Virus", "Host", "WiSHrank")):
            virus = row.get("Virus", "").strip()
            if not virus:
                continue
            try:
                rank = int(float(row.get("WiSHrank", "999999")))
            except ValueError:
                rank = 999999
            candidate = {
                "wish_host": row.get("Host", ""),
                "wish_log_likelihood": row.get("Ll", ""),
                "wish_pvalue": row.get("P-value", ""),
                "wish_rank": str(rank),
            }
            old = best.get(virus)
            if old is None or rank < int(old["wish_rank"]):
                best[virus] = candidate
    return best


def read_rafah(path: Path):
    best = {}
    with path.open(newline="", errors="ignore") as handle:
        for row in _reader(handle, path, ("Virus", "Host_genus", "RaFAH_rank")):
            virus = row.get("Virus", "").strip()
            if not virus:
                continue
            try:
                rank = int(float(row.get("RaFAH_rank", "999999")))
            except ValueError:
                rank = 999999
            candidate = {
                "rafah_host_genus": row.get("Host_genus", ""),
                "rafah_score": row.get("RaFAH_score", ""),
                "rafah_rank": str(rank),
                "rafah_translated_genus": row.get("Translated_genus", ""),
            }
            old = best.get(virus)
            if old is None or rank < int(old["rafah_rank"]):
                best[virus] = candidate
    return best


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--wish", required=True, type=Path)
    parser.add_argument("--rafah", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()

    wish = read_wish(args.wish)
    rafah = read_rafah(args.rafah)
    viruses = sorted(set(wish) | set(rafah))
    fields = [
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
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields)
        writer.writeheader()
        for virus in viruses:
            row = {"votu": virus}
            row.update(wish.get(virus, {}))
            row.update(rafah.get(virus, {}))
            writer.writerow(row)
    print(f"votu={len(viruses)} output={args.output}")


if __name__ == "__main__":
    main()
