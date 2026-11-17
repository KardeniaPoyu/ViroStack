"""The example module's own test: collected by pytest once the directory is modules/contig_stats/."""

import importlib.util
import subprocess
import sys
from pathlib import Path

SCRIPT = Path(__file__).resolve().parents[1] / "scripts/lengths.py"
spec = importlib.util.spec_from_file_location("contig_stats_lengths", SCRIPT)
lengths = importlib.util.module_from_spec(spec)
spec.loader.exec_module(lengths)


def test_n50_is_the_length_covering_half_of_the_total():
    assert lengths.n50([100, 300, 200, 400]) == 300
    assert lengths.n50([]) == 0


def test_contigs_below_the_minimum_length_are_left_out(tmp_path):
    contigs = tmp_path / "contigs.fa"
    contigs.write_text(">a\nACGTACGTAC\n>b\nACG\n>c\nACGTA\nCGTAC\n")
    table = tmp_path / "lengths.tsv"
    subprocess.run(
        [sys.executable, str(SCRIPT), "--contigs", str(contigs), "--min-length", "5", "--output", str(table)],
        check=True,
    )
    assert table.read_text() == "contigs\ttotal_bp\tn50_bp\n2\t20\t10\n"
