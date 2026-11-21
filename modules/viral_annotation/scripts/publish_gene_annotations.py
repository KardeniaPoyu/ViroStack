"""Project only recorded gene identities from the retained annotation table."""

import argparse
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "workflow/scripts"))
from lib.cells import ko_ids  # noqa: E402
from lib.content_hash import file_sha256  # noqa: E402
from lib.fasta import sequence_lengths  # noqa: E402
from lib.states import COMPLETED, EMPTY_CANDIDATES, NO_HITS, UNAVAILABLE, read_state, write_status  # noqa: E402
from lib.tables import read_tsv, write_tsv  # noqa: E402

FIELDS = ("votu", "gene_id", "start", "end", "strand", "ko_ids", "source", "flags")
GENE_COLUMNS = ("gene_id", "orf_id", "", "Unnamed: 0", "gene")


def position(value):
    return (int(value.partition(".")[0]) or None) if re.fullmatch(r"[0-9]+(?:\.0+)?", value) else None


def project(catalog, source, assessment, table, status, *, native):
    inputs = {path.resolve() for path in (catalog, source, assessment)}
    outputs = {table.resolve(), status.resolve()}
    if len(outputs) != 2 or outputs & inputs:
        raise ValueError("Gene product outputs must be distinct from their inputs")
    catalog_digest = file_sha256(catalog)
    records = []
    retained = {}
    if native:
        source_digest = file_sha256(source)
        lengths = sequence_lengths(catalog)
        fields, rows = read_tsv(source, ("scaffold", "amg_flags"))
        gene_key = next((name for name in GENE_COLUMNS if name in fields), None)
        if rows and gene_key is None:
            raise ValueError(f"{source}: native annotations have no recorded gene identifier")
        state = read_state(assessment)
        if state not in {COMPLETED, NO_HITS, EMPTY_CANDIDATES} or bool(rows) != (state == COMPLETED):
            raise ValueError(f"{assessment}: annotation rows disagree with the recorded state")
        if (state == EMPTY_CANDIDATES) != (not lengths):
            raise ValueError(f"{assessment}: recorded candidate state differs from the selected catalog")
        keys = set()
        for row in rows:
            votu, identity = row["scaffold"], row[gene_key]
            key = votu, identity
            if (
                votu not in lengths
                or not identity.strip()
                or identity.strip() in {"NA", "-", "N/A"}
                or key in keys
            ):
                raise ValueError(f"{source}: invalid catalog or duplicate gene identity {key!r}")
            keys.add(key)
            start, end = (position(row.get(name, "").strip()) for name in ("start_position", "end_position"))
            if start is None or end is None or not 1 <= start <= end <= lengths[votu]:
                start = end = None
            strand = row.get("strand")
            records.append(
                {
                    "votu": votu,
                    "gene_id": identity,
                    "start": start,
                    "end": end,
                    "strand": strand if strand in {"+", "-"} else None,
                    "ko_ids": ";".join(ko_ids(row.get("ko_id"))) or None,
                    "source": "dramv",
                    "flags": row["amg_flags"] or None,
                }
            )
        if file_sha256(source) != source_digest:
            raise ValueError(f"{source}: retained annotations changed during projection")
        retained["mge_annotations"] = {
            "path": source.resolve().relative_to(status.parent.resolve()).as_posix(),
            "sha256": source_digest,
        }
    else:
        state = UNAVAILABLE
    if file_sha256(catalog) != catalog_digest:
        raise ValueError(f"{catalog}: catalog changed during projection")
    write_tsv(table, records, FIELDS)
    write_status(
        status,
        state,
        origin="this_run",
        table_sha256=file_sha256(table),
        catalog_sha256=catalog_digest,
        retained_artifacts=retained,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("catalog", "source", "assessment", "table", "status"):
        parser.add_argument(f"--{name}", type=Path, required=True)
    parser.add_argument("--native", action="store_true")
    args = parser.parse_args()
    project(args.catalog, args.source, args.assessment, args.table, args.status, native=args.native)


if __name__ == "__main__":
    main()
