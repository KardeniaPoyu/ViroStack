"""Publish typed copies of saved independent host evidence and its row status."""

import argparse
from pathlib import Path
import sys

import yaml

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "workflow/scripts"))
from lib.content_hash import file_sha256  # noqa: E402
from lib.feature_products import declared_products  # noqa: E402
from lib.publish_products import publish_features  # noqa: E402
from lib.states import COMPLETED, EMPTY_CANDIDATES, NO_HITS, read_state, write_status  # noqa: E402
from lib.tables import read_tsv, write_tsv  # noqa: E402
from tables.source_functions import read_crispropendb  # noqa: E402

LINK_FIELDS = ("votu", "host_id", "host_rank", "source", "method", "score")


def project(catalog, source, source_status, table, status, links, links_status):
    module = Path(__file__).resolve().parents[1] / "module.yaml"
    fields = declared_products(yaml.safe_load(module.read_text()))["features"]["fields"]
    saved = read_crispropendb(source)
    records = {
        votu: {field: row.get(spec["compatibility_name"]) for field, spec in fields.items()}
        for votu, row in saved.items()
    }
    _, native = read_tsv(source, ("virus_id", "host", "host_rank", "method", "status"))
    edges = [
        {
            "votu": row["virus_id"],
            "host_id": row["host"],
            "host_rank": row["host_rank"],
            "source": "crispropendb",
            "method": row["method"],
            "score": "",
        }
        for row in native
        if row["status"] == "predicted"
    ]
    source_state = read_state(source_status)
    if edges and source_state in {EMPTY_CANDIDATES, NO_HITS}:
        raise ValueError(f"{source}: saved links contradict the producer state {source_state}")
    absence = EMPTY_CANDIDATES if source_state == EMPTY_CANDIDATES else NO_HITS
    publish_features(
        catalog, table, status, fields, records, COMPLETED if records else absence, source_state=source_state
    )
    write_tsv(links, edges, LINK_FIELDS)
    write_status(
        links_status,
        COMPLETED if edges else absence,
        origin="this_run",
        source_state=source_state,
        table_sha256=file_sha256(links),
        catalog_sha256=file_sha256(catalog),
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for flag in ("catalog", "source", "source-status", "table", "status", "links", "links-status"):
        parser.add_argument(f"--{flag}", required=True, type=Path)
    args = parser.parse_args()
    project(
        args.catalog, args.source, args.source_status, args.table, args.status, args.links, args.links_status
    )


if __name__ == "__main__":
    main()
