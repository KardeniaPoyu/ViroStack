"""Own PhaBOX execution and preserve its native evidence."""

import argparse
import csv
import json
import sys
from pathlib import Path

WORKFLOW_SCRIPTS = Path(__file__).resolve().parents[3] / "workflow/scripts"
sys.path.insert(0, str(WORKFLOW_SCRIPTS))
from catalogs.common import attempt, copy, copy_fasta, fasta, run, status, table  # noqa: E402


# parent_id/region_start/region_end: the input record an evidence row belongs to and the
# 1-based inclusive range of that record it describes (1..length for a whole record).
EVIDENCE_FIELDS = [
    "entity_id",
    "entity_type",
    "tool",
    "evidence_json",
    "parent_id",
    "region_start",
    "region_end",
]


def execute(a, work, query, run, settings):
    native = work / "phabox"
    native.mkdir()
    run(
        [
            "phabox2",
            "--task",
            "end_to_end",
            "--skip",
            "Y",
            "--len",
            settings["phabox_min_length_bp"],
            "--threads",
            a.threads,
            "--dbdir",
            a.database,
            "--contigs",
            query,
            "--outpth",
            native,
        ],
        a.log,
    )
    result = native / "final_prediction/final_prediction_summary.tsv"
    return native, result


def native_rows(path):
    with Path(path).open() as handle:
        lines = [line for line in handle if not line.startswith("##")]
    reader = csv.DictReader(lines, delimiter="\t")
    key = "Accession"
    if key not in (reader.fieldnames or []):
        raise ValueError(f"phabox missing required column: {key}")
    rows = list(reader)
    if any(None in row or any(value is None for value in row.values()) for row in rows):
        raise ValueError("Malformed phabox table")
    return rows, key


def run_native(a, settings, status_path=None):
    out = Path(a.output)
    out.mkdir(parents=True, exist_ok=True)
    status_path = out / "status.json" if status_path is None else status_path
    lengths = {record[0]: len(record[2]) for record in fasta(a.input)}
    if not lengths:
        table(out / "evidence.tsv", EVIDENCE_FIELDS, [])
        table(out / "native.tsv", ["status"], [])
        status(status_path, "empty_candidates", tool="phabox", records=0)
        return
    work = attempt(a.work)
    query = work / "query.fna"
    copy_fasta(a.input, query)
    _, result = execute(a, work, query, run, settings)
    copy(result, out / "native.tsv")
    rows, key = native_rows(result)
    evidence = []
    for row in rows:
        identifier = row[key]
        if identifier not in lengths:
            raise ValueError(f"phabox references unknown input ID: {identifier}")
        evidence.append(
            dict(
                entity_id=identifier,
                entity_type="sequence",
                tool="phabox",
                evidence_json=json.dumps({k: v for k, v in row.items() if k != "btop"}, sort_keys=True),
                parent_id=identifier,
                region_start=1,
                region_end=lengths[identifier],
            )
        )
    table(out / "evidence.tsv", EVIDENCE_FIELDS, evidence)
    status(
        status_path,
        "completed" if rows else "no_hits",
        tool="phabox",
        records=len(rows),
        input_records=len(lengths),
        context_supported=False,
        native_work=str(work),
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input", required=True)
    p.add_argument("--database", required=True)
    p.add_argument("--output", required=True)
    p.add_argument("--work", required=True)
    p.add_argument("--log", required=True)
    p.add_argument("--threads", type=int, default=8)
    p.add_argument("--settings", required=True)
    p.add_argument("--status", required=True, type=Path)
    a = p.parse_args()
    run_native(a, json.loads(a.settings), a.status)


if __name__ == "__main__":
    main()
