"""Project recorded MAG function results to a per-representative table."""

import argparse
import sys
from pathlib import Path

SCRIPTS = Path(__file__).resolve().parents[3] / "workflow/scripts"
sys.path[:0] = [str(SCRIPTS), str(SCRIPTS / "integration")]
from lib.content_hash import file_sha256  # noqa: E402
from lib.states import COMPLETED, DISABLED, EMPTY_CANDIDATES, NO_HITS, write_status  # noqa: E402
from lib.tables import read_tsv, write_tsv  # noqa: E402
from mag_function_input import HIT_STATES, mag_function_states, mag_functions  # noqa: E402

COUNTS = {
    "mag_function_count": "Distinct retained database and annotation pairs.",
    "mag_ko_count": "Distinct recorded KO identifiers.",
    "mag_other_annotation_count": "Distinct retained non-KO database and annotation pairs.",
}
COLUMNS = [
    {"name": name, "type": "integer", "unit": "count", "minimum": 0, "nullable": False, "description": text}
    for name, text in COUNTS.items()
]


def project(mag_set, function, function_status, table, status):
    digests = {path: file_sha256(path) for path in (mag_set, function, function_status)}
    outputs = {table.resolve(), status.resolve()}
    if len(outputs) != 2 or outputs & {path.resolve() for path in digests}:
        raise ValueError("MAG feature outputs must be distinct from their inputs")
    _, members = read_tsv(mag_set, ("mag_id",))
    ids = [row["mag_id"] for row in members]
    if any(not identifier.strip() for identifier in ids) or len(ids) != len(set(ids)):
        raise ValueError(f"{mag_set}: blank or duplicate representative MAG IDs")
    entries = mag_functions(function, ids, typed=True)
    states = mag_function_states(function_status, ids, entries, typed=True)
    records = []
    for identifier in ids:
        entry = entries[identifier]
        observed = set(states[identifier].values())
        state = COMPLETED if observed & HIT_STATES else NO_HITS if "run_no_hit" in observed else DISABLED
        records.append(
            {
                "mag_id": identifier,
                "state": state,
                "mag_function_count": len({(db, name) for db, name, _ in entry["pairs"]}),
                "mag_ko_count": len(entry["kos"]),
                "mag_other_annotation_count": len(entry["other"]),
            }
        )
    if any(file_sha256(path) != expected for path, expected in digests.items()):
        raise ValueError("MAG function inputs changed during projection")
    write_tsv(table, records, ("mag_id", "state", *COUNTS))
    write_status(
        status,
        COMPLETED if records else EMPTY_CANDIDATES,
        origin="this_run",
        table_sha256=file_sha256(table),
        representative_set_sha256=digests[mag_set],
        retained_files_sha256={
            "mag_function": digests[function],
            "mag_function_status": digests[function_status],
        },
        columns=COLUMNS,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("mag-set", "function", "function-status", "table", "status"):
        parser.add_argument(f"--{name}", required=True, type=Path)
    args = parser.parse_args()
    project(args.mag_set, args.function, args.function_status, args.table, args.status)


if __name__ == "__main__":
    main()
