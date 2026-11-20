"""Project a saved PhaBOX table using the existing feature writer."""

import argparse
import json
import sys
from pathlib import Path

import yaml

from saved_table import read_phabox

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "workflow/scripts"))
from lib.fasta import read_fasta  # noqa: E402
from lib.publish_products import publish_features  # noqa: E402
from lib.states import COMPLETED, EMPTY_CANDIDATES, FILTERED_ALL, NO_HITS, public_state  # noqa: E402

USABLE = {COMPLETED, EMPTY_CANDIDATES, FILTERED_ALL, NO_HITS}


def project(catalog, native, table, status, source_status=None):
    manifest = Path(__file__).resolve().parents[1] / "module.yaml"
    fields = yaml.safe_load(manifest.read_text(encoding="utf-8"))["provides"]["phabox"]["fields"]
    ids = [name for name, _ in read_fasta(catalog)]
    source_state = (
        public_state(json.loads(source_status.read_text(encoding="utf-8"))["state"])
        if source_status is not None
        else COMPLETED
    )
    if source_state not in USABLE:
        raise ValueError(f"Unusable annotation result state: {source_state}")
    raw = read_phabox(native) if source_state != EMPTY_CANDIDATES else {}
    field_by_source = {spec["compatibility_name"]: name for name, spec in fields.items()}
    records = {
        votu: {field_by_source[key]: value for key, value in record.items() if key in field_by_source}
        for votu, record in raw.items()
    }
    if not ids:
        state = EMPTY_CANDIDATES
    elif records:
        state = COMPLETED
    else:
        state = FILTERED_ALL if source_state == FILTERED_ALL else NO_HITS
    publish_features(catalog, table, status, fields, records, state, source_state=source_state)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("catalog", "native", "table", "status"):
        parser.add_argument(f"--{name}", required=True, type=Path)
    parser.add_argument("--source-status", type=Path)
    args = parser.parse_args()
    project(args.catalog, args.native, args.table, args.status, args.source_status)


if __name__ == "__main__":
    main()
