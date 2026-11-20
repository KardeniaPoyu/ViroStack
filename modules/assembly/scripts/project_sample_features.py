"""Publish sample features from existing assembly contig statistics and states."""

from __future__ import annotations

import argparse
import json
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "workflow/scripts"))
from lib.content_hash import file_sha256  # noqa: E402
from lib.contracts import schema_registry, validate_product  # noqa: E402
from lib.fasta import n50, sequence_lengths  # noqa: E402
from lib.states import COMPLETED, EMPTY_CANDIDATES, read_state, write_status  # noqa: E402
from lib.tables import write_tsv  # noqa: E402

FEATURES = [
    {"name": "origin", "type": "string", "unit": "label", "nullable": False},
    {"name": "contigs", "type": "integer", "unit": "records", "nullable": False},
    {"name": "total_bases", "type": "integer", "unit": "bp", "nullable": False},
    {"name": "n50", "type": "integer", "unit": "bp", "nullable": True},
    {"name": "max_length", "type": "integer", "unit": "bp", "nullable": True},
    {"name": "state", "type": "string", "unit": "state", "nullable": False},
]
FIELDS = ("sample_id", *(field["name"] for field in FEATURES))


def assembly_measurements(sample: str, fasta: Path, origin: str, status: Path) -> dict:
    """Use the historical statistics and public states for the selected contigs."""
    lengths = list(sequence_lengths(fasta).values())
    state = read_state(status) if origin == "produced" else COMPLETED
    if not lengths:
        state = EMPTY_CANDIDATES
    return {
        "sample_id": sample,
        "origin": origin,
        "contigs": len(lengths),
        "total_bases": sum(lengths),
        "n50": n50(lengths),
        "max_length": max(lengths, default=None),
        "state": state,
    }


def publish_assembly_features(
    samples: list[str], contigs: list[Path], statuses: list[Path], outdir: Path
) -> None:
    """Write the ordered feature table, then publish its content-bound status."""
    if (
        not isinstance(samples, list)
        or any(not isinstance(sample, str) or not sample.strip() for sample in samples)
        or len(samples) != len(set(samples))
    ):
        raise ValueError("Samples must be an ordered list of distinct nonempty IDs")
    if len(contigs) != len(samples) or len(statuses) != len(samples):
        raise ValueError("Provide one contig file and one status for each sample")
    table = outdir / "sample_features.tsv"
    status = outdir / "sample_features.status.json"
    protected = {path.resolve() for path in (*contigs, *statuses)}
    if any(path.is_dir() or path.resolve() in protected for path in (table, status)):
        raise ValueError("Assembly feature outputs must be files separate from the inputs")
    rows = [
        assembly_measurements(sample, fasta, "produced", receipt)
        for sample, fasta, receipt in zip(samples, contigs, statuses, strict=True)
    ]
    schema = schema_registry(ROOT / "schemas")["sample_features@1"]
    outdir.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".assembly-features-", dir=outdir) as work:
        staged_table = Path(work) / table.name
        staged_status = Path(work) / status.name
        write_tsv(staged_table, rows, FIELDS)
        validate_product(staged_table, schema, columns=FEATURES)
        write_status(
            staged_status,
            COMPLETED,
            origin="this_run",
            sample_ids=samples,
            columns=FEATURES,
            table_sha256=file_sha256(staged_table),
        )
        staged_table.replace(table)
        staged_status.replace(status)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--samples", type=json.loads, required=True)
    parser.add_argument("--contigs", type=Path, nargs="*", required=True)
    parser.add_argument("--statuses", type=Path, nargs="*", required=True)
    parser.add_argument("--outdir", type=Path, required=True)
    args = parser.parse_args()
    publish_assembly_features(args.samples, args.contigs, args.statuses, args.outdir)


if __name__ == "__main__":
    main()
