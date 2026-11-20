"""Produce sequence composition and its catalog/table identity."""

import argparse
from collections import Counter
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "workflow/scripts"))
from lib.fasta import read_fasta
from lib.content_hash import file_sha256
from lib.states import COMPLETED, EMPTY_CANDIDATES, write_status
from lib.tables import write_tsv


def compute(catalog, output, status):
    catalog_hash = file_sha256(catalog)
    rows = {}
    for name, sequence in read_fasta(catalog):
        if name in rows or not sequence:
            raise ValueError(f"Duplicate representative or empty sequence: {name}")
        bases = Counter(sequence.upper())
        canonical = sum(bases[base] for base in "ACGT")
        rows[name] = {
            "votu": name,
            "gc_fraction": (bases["G"] + bases["C"]) / canonical if canonical else None,
            "canonical_bases": canonical,
            "ambiguous_bases": len(sequence) - canonical,
        }
    if file_sha256(catalog) != catalog_hash:
        raise ValueError("Catalog changed while computing features")
    write_tsv(output, rows.values(), ("votu", "gc_fraction", "canonical_bases", "ambiguous_bases"))
    write_status(
        status,
        COMPLETED if rows else EMPTY_CANDIDATES,
        catalog_sha256=catalog_hash,
        table_sha256=file_sha256(output),
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for flag in ("catalog", "table", "status"):
        parser.add_argument("--" + flag, required=True, type=Path)
    args = parser.parse_args()
    compute(args.catalog, args.table, args.status)


if __name__ == "__main__":
    main()
