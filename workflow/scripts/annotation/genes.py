"""Predict catalog genes with the existing Prodigal metagenome protocol."""

from __future__ import annotations
import argparse, sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "catalogs"))
from common import fasta, run, status, write_fasta, require, tool_input


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--input", required=True)
    p.add_argument("--output", required=True)
    p.add_argument("--log", required=True)
    a = p.parse_args()
    out = Path(a.output)
    out.mkdir(parents=True, exist_ok=True)
    if not fasta(a.input):
        write_fasta(out / "proteins.faa", [])
        write_fasta(out / "genes.fna", [])
        (out / "genes.gff").write_text("##gff-version 3\n")
        (out / "genes.stat").write_text("")
        status(out / "status.json", "empty_candidates")
        return
    run(
        [
            "prodigal",
            "-p",
            "meta",
            "-i",
            tool_input(a.input, out / "input.fna"),
            "-a",
            out / "proteins.faa",
            "-d",
            out / "genes.fna",
            "-f",
            "gff",
            "-o",
            out / "genes.gff",
            "-s",
            out / "genes.stat",
        ],
        a.log,
    )
    for name in ("proteins.faa", "genes.fna", "genes.gff", "genes.stat"):
        require(out / name)
    status(
        out / "status.json", "completed", protein_count=len(fasta(out / "proteins.faa")), output_format="gff3"
    )


if __name__ == "__main__":
    main()
