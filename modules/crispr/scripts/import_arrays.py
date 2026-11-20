#!/usr/bin/env python3
"""Materialize an explicitly identified previous MinCED result for catalog rematching."""

import argparse
import gzip
import hashlib
import sys
from tempfile import TemporaryDirectory
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "workflow/scripts"))

from control.identity import atomic_json, file_hash  # noqa: E402
from array_tables import array_paths, read_array_manifest  # noqa: E402
from lib.fasta import GZIP_SIGNATURE  # noqa: E402
from lib.producer_states import producer_record  # noqa: E402


def checked_bytes(path, expected):
    payload = path.read_bytes()
    if hashlib.sha256(payload).hexdigest() != expected:
        raise ValueError(f"{path}: differs from recorded output SHA-256")
    return payload


def sample_spacers(payload, sample, style):
    """Check archived FASTA IDs and publish the same sample-prefixed query convention as MinCED."""
    if payload.startswith(GZIP_SIGNATURE):
        payload = gzip.decompress(payload)
    output, seen = [], set()
    bases = False
    for raw in payload.decode("utf-8").splitlines():
        line = raw.strip()
        if line.startswith(">"):
            if seen and not bases:
                raise ValueError("Archived spacer record has no sequence")
            description = line[1:].strip()
            identifier = description.split(maxsplit=1)[0] if description else ""
            if not identifier or identifier in seen:
                raise ValueError("Archived spacer FASTA has a blank or repeated ID")
            seen.add(identifier)
            bases = False
            prefix = sample + "|"
            if style == "sample_prefix":
                if not identifier.startswith(prefix) or identifier == prefix:
                    raise ValueError(f"Archived spacer ID has the wrong sample prefix for {sample}")
                prefix = ""
            output.append(f">{prefix}{description}")
        elif line:
            if not seen:
                raise ValueError("Archived spacer sequence precedes its FASTA header")
            bases = True
            output.append(line)
    if seen and not bases:
        raise ValueError("Archived spacer record has no sequence")
    return ("\n".join(output) + "\n" if output else ""), len(seen)


def array_gff(payload):
    """Check the structure of archived GFF features and accept a genuine empty report."""
    if payload.startswith(GZIP_SIGNATURE):
        payload = gzip.decompress(payload)
    for line in payload.decode("utf-8-sig").splitlines():
        if line == "##FASTA":
            break
        if line.strip() and not line.startswith("#") and len(line.split("\t")) != 9:
            raise ValueError("Archived arrays must contain nine-column GFF features")
    return payload


def output_directory(args, paths):
    out = args.output.resolve()
    sources = {args.manifest.resolve(), args.assembly.resolve(), *paths.values()}
    if any(source.is_relative_to(out) for source in sources):
        raise ValueError("Output directory overlaps an archived input")
    if args.output.is_symlink() or any(
        (out / filename).is_symlink() for filename in ("spacers.fna", "arrays.gff", "status.json")
    ):
        raise ValueError("Symlinks cannot serve as CRISPR array outputs")
    return out


def import_arrays(args):
    records = read_array_manifest(args.manifest)
    try:
        entry = records[args.sample]
    except KeyError:
        raise ValueError(f"No recorded MinCED outputs for {args.sample}") from None
    paths = array_paths(args.manifest, entry)
    if len(set(paths.values())) != 2:
        raise ValueError("Archived spacer FASTA and array GFF must be distinct files")
    if paths != {"spacers": args.spacers.resolve(), "arrays": args.arrays.resolve()}:
        raise ValueError("Archived MinCED paths differ from the declared workflow inputs")
    out = output_directory(args, paths)
    if entry["min_repeats"] != args.min_repeats:
        raise ValueError(f"Recorded MinCED min_repeats differs for {args.sample}")
    assembly_hash = file_hash(args.assembly)
    if assembly_hash != entry["assembly_sha256"]:
        raise ValueError(f"Assembly SHA-256 differs for {args.sample}")
    spacers = checked_bytes(paths["spacers"], entry["spacers"]["sha256"])
    arrays = array_gff(checked_bytes(paths["arrays"], entry["arrays"]["sha256"]))
    normalized, count = sample_spacers(spacers, args.sample, entry["spacer_id_style"])
    out.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=out, prefix=".arrays-") as temporary:
        staged = Path(temporary)
        (staged / "spacers.fna").write_text(normalized, encoding="utf-8")
        (staged / "arrays.gff").write_bytes(arrays)
        atomic_json(
            staged / "status.json",
            {
                **producer_record("completed" if count else "no_spacers_detected", spacers=count),
                "origin": "imported_minced",
                "assembly_sha256": assembly_hash,
                "min_repeats": args.min_repeats,
                "minced_version": entry["minced_version"],
                "manifest": str(args.manifest.resolve()),
                "sources": {role: entry[role]["sha256"] for role in paths},
            },
        )
        for filename in ("spacers.fna", "arrays.gff", "status.json"):
            (staged / filename).replace(out / filename)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("manifest", "assembly", "spacers", "arrays", "output"):
        parser.add_argument(f"--{key}", type=Path, required=True)
    parser.add_argument("--sample", required=True)
    parser.add_argument("--min-repeats", type=int, required=True)
    args = parser.parse_args()
    try:
        import_arrays(args)
    except (OSError, ValueError) as exc:
        parser.exit(2, f"CRISPR array import refused: {exc}\n")


if __name__ == "__main__":
    main()
