"""CheckV quality assessment for an explicitly selected representative catalog."""

import argparse
import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "workflow/scripts" / "catalogs"))
from common import attempt, copy, fasta, run, status, table, tool_input


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input", required=True)
    p.add_argument("--database", required=True)
    p.add_argument("--output", required=True)
    p.add_argument("--work", required=True)
    p.add_argument("--log", required=True)
    p.add_argument("--threads", type=int, default=8)
    a = p.parse_args()
    out = Path(a.output)
    out.mkdir(parents=True, exist_ok=True)
    records = fasta(a.input)
    if not records:
        table(
            out / "quality_summary.tsv", ["contig_id", "checkv_quality", "completeness", "contamination"], []
        )
        table(out / "complete_genomes.tsv", ["contig_id"], [])
        table(out / "contamination.tsv", ["contig_id"], [])
        status(out / "status.json", "empty_candidates", scope="catalog_representatives", input_count=0)
        return
    work = attempt(a.work)
    native = work / "checkv"
    query = tool_input(a.input, work / "input.fna")
    run(["checkv", "end_to_end", query, native, "-t", a.threads, "-d", a.database], a.log)
    with (native / "quality_summary.tsv").open(newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    ids = [row.get("contig_id") for row in rows]
    if len(ids) != len(set(ids)) or set(ids) != {row[0] for row in records}:
        raise ValueError("CheckV quality IDs must match catalog representatives exactly")
    for name in ("quality_summary.tsv", "complete_genomes.tsv", "contamination.tsv"):
        copy(native / name, out / name)
    status(
        out / "status.json",
        "completed",
        scope="catalog_representatives",
        input_count=len(records),
        native_output=str(native),
    )


if __name__ == "__main__":
    main()
