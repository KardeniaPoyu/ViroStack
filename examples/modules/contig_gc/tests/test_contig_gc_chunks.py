"""The contig_gc table is the same whether it is computed whole or in chunks (lib.chunks.equal_when_split)."""

import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parents[1]
REPO = next(p for p in HERE.parents if (p / "workflow/scripts/lib/chunks.py").is_file())
sys.path.insert(0, str(REPO / "workflow/scripts"))
from lib.chunks import equal_when_split  # noqa: E402

FASTA = "".join(f">c{i} sample contig\n{'ACGT' * (i + 1)}{'GG' * i}\n" for i in range(12))


def run(contigs, table):
    subprocess.run(
        [sys.executable, str(HERE / "scripts/gc.py"), "--contigs", str(contigs), "--output", str(table)],
        check=True,
    )


def test_contig_gc_table_is_equal_in_chunks(tmp_path):
    for pieces in (2, 3, 12, 20):
        assert equal_when_split(run, FASTA, pieces, tmp_path / str(pieces))
