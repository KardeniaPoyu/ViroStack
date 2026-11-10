#!/usr/bin/env python3
"""Create the deterministic catalog fixture in a new external project directory."""

import argparse
import hashlib
import json
import random
from pathlib import Path
import shutil


def sequence(seed):
    rng = random.Random(seed)
    return "".join("ACGT"[rng.randrange(4)] for _ in range(5000))


def fasta(path, records):
    with path.open("w", encoding="utf-8", newline="\n") as handle:
        for name, seq in records:
            handle.write(">" + name + "\n")
            for start in range(0, len(seq), 80):
                handle.write(seq[start : start + 80] + "\n")


def create(destination):
    destination = Path(destination).expanduser()
    if destination.exists() or destination.is_symlink():
        raise ValueError("Project destination already exists; refusing overwrite")
    destination = destination.resolve()
    checkout = Path(__file__).resolve().parents[2]
    if destination == checkout or checkout in destination.parents:
        raise ValueError("Project destination must be outside the source checkout")
    if not destination.parent.is_dir():
        raise ValueError("Project parent directory must already exist")
    source = Path(__file__).resolve().parent
    expected = json.loads((source / "expected.json").read_text())
    destination.mkdir(mode=0o700)
    # The directory is newly created; if a later step fails, retain it for inspection.
    (destination / "inputs").mkdir()
    (destination / "profile").mkdir()
    for name in ("config.yaml", "expected.json", "check_expected.py"):
        shutil.copyfile(source / name, destination / name)
    shutil.copyfile(source / "profile/config.yaml", destination / "profile/config.yaml")
    first, other = sequence(104729), sequence(130363)
    fasta(destination / "inputs/sample_a.fna", [("duplicate_a", first), ("distinct_b", other)])
    fasta(destination / "inputs/sample_b.fna", [("duplicate_c", first)])
    (destination / "inputs/samples.tsv").write_text(
        "sample\tviral_candidates\nsample_a\tinputs/sample_a.fna\nsample_b\tinputs/sample_b.fna\n",
        encoding="utf-8",
    )
    for name, expected_hash in expected["input_files"].items():
        actual = hashlib.sha256((destination / "inputs" / name).read_bytes()).hexdigest()
        if actual != expected_hash:
            raise ValueError(
                f"Generated input differs from recorded fixture: {name}; preserve the directory for inspection"
            )
    print(destination / "config.yaml")
    print("Synthetic fixture created; no workflow or scientific tool was run.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--project",
        required=True,
        type=Path,
        help="New project directory outside the checkout; parent must exist",
    )
    args = parser.parse_args()
    create(args.project)


if __name__ == "__main__":
    main()
