"""Project the IMG/VR metadata of each vOTU's designated best target into a feature product.

The metadata table is an imported reference table (`result_summary.imports.imgvr_metadata`); the
designated target comes from the IMG/VR feature product of this run. The cells are the ones the earlier
summary wrote: the target's `Taxonomic classification`, `Host taxonomy prediction` and `Host prediction
method`, blank when the metadata has no row for the target.
"""

import argparse
import csv
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
sys.path[:0] = [str(ROOT), str(ROOT / "workflow/scripts")]
from lib.publish_products import publish_features  # noqa: E402
from lib.states import COMPLETED, EMPTY_CANDIDATES, NO_HITS, public_state  # noqa: E402
from modules.viral_annotation.scripts.native_tables import imgvr_metadata  # noqa: E402

FIELDS = {
    "lineage": {"type": "string", "unit": "lineage", "compatibility_name": "imgvr_lineage"},
    "host": {"type": "string", "unit": "label", "compatibility_name": "imgvr_host"},
    "host_method": {"type": "string", "unit": "label", "compatibility_name": "imgvr_host_method"},
}
COLUMNS = {
    "lineage": "Taxonomic classification",
    "host": "Host taxonomy prediction",
    "host_method": "Host prediction method",
}


def designated_targets(table):
    with Path(table).open(newline="", encoding="utf-8") as handle:
        return {row["votu"]: row["uvig"] for row in csv.DictReader(handle, delimiter="\t") if row["uvig"]}


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("catalog", "imgvr-table", "imgvr-status", "metadata", "table", "status"):
        parser.add_argument(f"--{name}", required=True, type=Path)
    args = parser.parse_args(argv)
    source = json.loads(args.imgvr_status.read_text(encoding="utf-8"))
    targets = designated_targets(args.imgvr_table)
    found = imgvr_metadata(args.metadata, set(targets.values()))
    records = {
        votu: {field: found.get(uvig, {}).get(column, "") for field, column in COLUMNS.items()}
        for votu, uvig in targets.items()
    }
    source_state = public_state(source["state"])
    state = EMPTY_CANDIDATES if source_state == EMPTY_CANDIDATES else (COMPLETED if records else NO_HITS)
    publish_features(args.catalog, args.table, args.status, FIELDS, records, state, source_state=COMPLETED)


if __name__ == "__main__":
    main()
