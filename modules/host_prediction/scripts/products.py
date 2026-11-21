"""Publish typed copies of already reported host results and summary columns."""

import argparse
import json
import math
from pathlib import Path
import sys

import yaml

SCRIPTS = Path(__file__).resolve().parents[3] / "workflow/scripts"
sys.path[:0] = [str(SCRIPTS), str(SCRIPTS / "summary"), str(SCRIPTS / "tables")]
from lib.content_hash import file_sha256  # noqa: E402
from lib.feature_products import declared_products  # noqa: E402
from lib.publish_products import publish_features  # noqa: E402
from lib.states import COMPLETED, EMPTY_CANDIDATES, NO_HITS, write_status  # noqa: E402
from lib.tables import read_tsv, write_tsv  # noqa: E402
from source_branches import is_host_prediction  # noqa: E402
from prediction_record import iphop_from_record  # noqa: E402

LINK_FIELDS = ("votu", "host_id", "host_rank", "source", "method", "score")
HOST_COLUMNS = {
    "default": ("Host genus", "genus"),
    "custom_MAG": ("Host genus", "genus"),
    "custom_MAG_genome": ("Host genome", "genome"),
}


def reported_links(source):
    """Project saved rows directly. Preserve the database mode and the original score text."""
    _, rows = read_tsv(source, ("virus_id", "database_mode", "native_prediction"))
    links = {}
    for row in rows:
        mode = row["database_mode"]
        if mode not in HOST_COLUMNS:
            raise ValueError(f"{source}: unrecognized saved report mode {mode!r}")
        values = json.loads(row["native_prediction"])
        host_column, rank = HOST_COLUMNS[mode]
        host = values.get(host_column, "")
        if not is_host_prediction(host):
            continue
        key = (row["virus_id"], host, rank, f"iphop:{mode}", values.get("List of methods") or "iPHoP")
        score = values.get("Confidence score")
        if score is None or str(score).strip().lower() in {"", "na", "n/a", "-"}:
            score = ""
        else:
            score = str(score)
            try:
                numeric = float(score)
            except ValueError as exc:
                raise ValueError(f"{source}: invalid recorded confidence score {score!r}") from exc
            if not math.isfinite(numeric):
                raise ValueError(f"{source}: nonfinite recorded confidence score {score!r}")
        if links.setdefault(key, score) != score:
            raise ValueError(f"{source}: conflicting recorded scores for one typed link {key!r}")
    return [dict(zip(LINK_FIELDS, (*key, score))) for key, score in links.items()]


def project(catalog, record, source, table, status, links, links_status):
    module = Path(__file__).resolve().parents[1] / "module.yaml"
    fields = declared_products(yaml.safe_load(module.read_text()))["features"]["fields"]
    identity = json.loads(Path(record).read_text())
    if identity.get("query_sha256") != file_sha256(catalog):
        raise ValueError(f"{record}: saved query does not match the selected catalog")
    saved, source_state = iphop_from_record(record)
    records = {
        votu: {field: row.get(spec["compatibility_name"]) for field, spec in fields.items()}
        for votu, row in saved.items()
    }
    source_digest = file_sha256(source)
    edges = reported_links(source)
    if file_sha256(source) != source_digest:
        raise ValueError(f"{source}: saved evidence table changed during projection")
    if edges and source_state == EMPTY_CANDIDATES:
        raise ValueError("Saved links disagree with the empty catalog")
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
        retained_files_sha256={"host_evidence": source_digest},
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for flag in ("catalog", "record", "source", "table", "status", "links", "links-status"):
        parser.add_argument(f"--{flag}", required=True, type=Path)
    args = parser.parse_args()
    project(args.catalog, args.record, args.source, args.table, args.status, args.links, args.links_status)


if __name__ == "__main__":
    main()
