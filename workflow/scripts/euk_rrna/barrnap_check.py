"""Check that a barrnap FASTA holds exactly the sequences its GFF reports.

barrnap writes the GFF to stdout and the FASTA through ``--outseq``; a killed or truncated
write leaves fewer FASTA records than GFF features. That must fail the job, not pass silently.
"""

from __future__ import annotations

import argparse
from pathlib import Path


def count_gff_features(path: Path) -> int:
    """Feature lines: not comments, at least the nine GFF columns."""
    count = 0
    for line in Path(path).read_text(encoding="utf-8").splitlines():
        if line and not line.startswith("#") and len(line.split("\t")) >= 9:
            count += 1
    return count


def count_fasta_records(path: Path) -> int:
    return sum(1 for line in Path(path).read_text(encoding="utf-8").splitlines() if line.startswith(">"))


def check(gff: Path, fasta: Path) -> int:
    """Return the feature count; a missing FASTA is an empty one only when the GFF has no features."""
    features = count_gff_features(gff)
    if not fasta.is_file():
        if features:
            raise ValueError(f"barrnap reported {features} features in {gff} but did not create {fasta}")
        fasta.write_text("", encoding="utf-8")
        return 0
    records = count_fasta_records(fasta)
    if records != features:
        raise ValueError(
            f"barrnap GFF has {features} features but FASTA has {records} sequences "
            f"({gff.name} vs {fasta.name}): truncated write; rerun the job"
        )
    return features


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--gff", type=Path, required=True)
    parser.add_argument("--fasta", type=Path, required=True)
    args = parser.parse_args(argv)
    try:
        check(args.gff, args.fasta)
    except ValueError as error:
        raise SystemExit(f"euk_rrna: {error}") from error


if __name__ == "__main__":
    main()
