"""Copy a bound FASTA and record the whole-file digest."""

import argparse
import json
import shutil
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "workflow/scripts"))
from lib.content_hash import file_sha256  # noqa: E402


def publish(source, fasta, manifest):
    if fasta.parent != manifest.parent or source.resolve() in {fasta.resolve(), manifest.resolve()}:
        raise ValueError("Protein product files must share an output directory separate from the input")
    manifest.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".protein-product-", dir=manifest.parent) as scratch:
        draft = Path(scratch)
        copy = draft / fasta.name
        shutil.copyfile(source, copy)
        digest = file_sha256(copy)
        if file_sha256(source) != digest:
            raise ValueError("Selected protein FASTA changed while copying")
        record = {
            "metadata": {"fasta_sha256": digest},
            "files": {"fasta": fasta.name},
        }
        receipt = draft / manifest.name
        receipt.write_text(json.dumps(record, indent=2) + "\n")
        copy.replace(fasta)
        receipt.replace(manifest)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for option in ("source", "fasta", "manifest"):
        parser.add_argument(f"--{option}", type=Path, required=True)
    args = parser.parse_args()
    publish(args.source, args.fasta, args.manifest)


if __name__ == "__main__":
    main()
