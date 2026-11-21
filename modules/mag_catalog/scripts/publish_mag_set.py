"""Publish representative identities from the existing MAG delivery."""

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "workflow/scripts"))
from lib.content_hash import file_sha256  # noqa: E402
from lib.states import COMPLETED, EMPTY_CANDIDATES, write_status  # noqa: E402
from lib.tables import read_tsv, write_tsv  # noqa: E402
from operations import bins  # noqa: E402

FIELDS = ("mag_id", "sample_id", "genome_sha256")


def project(genomes, quality, table, status, *, taxonomy=None, membership=None):
    _, quality_rows = read_tsv(quality, ("mag_id", "genome_sha256"))
    quality_by_id = {row["mag_id"]: row for row in quality_rows}
    if len(quality_by_id) != len(quality_rows):
        raise ValueError(f"{quality}: duplicate representative identity")
    samples = {}
    if membership is not None:
        _, rows = read_tsv(membership, ("mag_id", "source_sample"))
        for row in rows:
            identifier, sample = row["mag_id"], row["source_sample"]
            if identifier not in quality_by_id:
                raise ValueError(f"{membership}: sample origin outside the MAG set")
            if sample not in {"", "NA"} and samples.setdefault(identifier, sample) != sample:
                raise ValueError(f"{membership}: conflicting sample origin for {identifier}")
    records, seen = [], set()
    root = genomes.resolve()
    for genome in bins(genomes, allow_empty=True):
        identifier = genome.stem
        if identifier in seen or not genome.resolve().is_relative_to(root):
            raise ValueError(f"{genome}: duplicate identity or file outside the representative directory")
        digest = file_sha256(genome)
        if identifier not in quality_by_id or quality_by_id[identifier]["genome_sha256"] != digest:
            raise ValueError(f"{genome}: does not match the recorded representative quality input")
        seen.add(identifier)
        records.append({"mag_id": identifier, "sample_id": samples.get(identifier), "genome_sha256": digest})
    if seen != quality_by_id.keys():
        raise ValueError(f"{quality}: representative IDs do not match the delivered genomes")
    outputs = {table.resolve(), status.resolve()}
    protected = {path.resolve() for path in (quality, taxonomy, membership) if path is not None}
    if len(outputs) != 2 or outputs & protected or any(path.is_relative_to(root) for path in outputs):
        raise ValueError("MAG set outputs must be distinct from their inputs")
    retained = {}
    if taxonomy is not None:
        digest = file_sha256(taxonomy)
        _, rows = read_tsv(taxonomy, ("mag_id", "taxonomy"))
        classified = {row["mag_id"] for row in rows}
        if len(classified) != len(rows) or not classified <= seen:
            raise ValueError(f"{taxonomy}: repeated or foreign MAG IDs")
        if file_sha256(taxonomy) != digest:
            raise ValueError(f"{taxonomy}: changed during verification")
        retained["taxonomy"] = digest
    write_tsv(table, records, FIELDS)
    write_status(
        status,
        COMPLETED if records else EMPTY_CANDIDATES,
        origin="this_run",
        table_sha256=file_sha256(table),
        retained_files_sha256=retained,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for option in ("genomes", "quality", "table", "status"):
        parser.add_argument(f"--{option}", type=Path, required=True)
    parser.add_argument("--taxonomy", type=Path)
    parser.add_argument("--membership", type=Path)
    args = parser.parse_args()
    project(
        args.genomes,
        args.quality,
        args.table,
        args.status,
        taxonomy=args.taxonomy,
        membership=args.membership,
    )


if __name__ == "__main__":
    main()
