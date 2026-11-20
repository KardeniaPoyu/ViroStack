"""Combine declared completed reference search receipts without guessing files."""

import argparse, csv
from pathlib import Path

FIELDS = [
    "catalog",
    "version",
    "reference_fasta",
    "blast",
    "query_sha256",
    "reference_sha256",
    "search_evalue",
    "search_status",
]


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--receipts", nargs="+", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()
    rows = []
    seen = set()
    for path in args.receipts:
        with Path(path).open(newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            if reader.fieldnames != FIELDS:
                raise ValueError(f"Invalid search receipt: {path}")
            data = list(reader)
        if len(data) != 1 or data[0]["search_status"] != "completed" or data[0]["catalog"] in seen:
            raise ValueError(f"Invalid or duplicate search receipt: {path}")
        seen.add(data[0]["catalog"])
        rows.extend(data)
    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=FIELDS, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
