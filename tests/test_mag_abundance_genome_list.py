"""Audit V51: one genome list is CoverM's reference and the delivered MAG abundance.

``inputs.mags`` feeds ``mag_abundance`` directly. ``operations.bins`` accepts ``.fa``, ``.fna`` and
``.fasta``, but CoverM was given the directory with ``--genome-fasta-extension fa``, so a directory
holding ``M001.fa``, ``M002.fna`` and ``M003.fasta`` was quantified against M001 alone: the other two
MAGs were missing from the table, and relative abundance and ``unmapped`` were computed against the
smaller reference. CoverM now gets the files of ``bins`` explicitly (``--genome-fasta-files``), and a
table that does not name exactly those genomes is refused before it is published.

The ``coverm`` here is a stand-in that follows CoverM 0.8.0 as its source reads (no real CoverM runs):
``-d/--genome-fasta-directory`` takes a directory entry when its file name ends with the
``-x/--genome-fasta-extension`` (default ``fna``; ``bird_tool_utils`` ``parse_list_of_genome_fasta_files``);
``-f/--genome-fasta-files`` takes the paths that follow and conflicts with ``-d``; a genome's name is its
file stem after one ``.gz``/``.bz``/``.xz`` is cut (``genome_parsing.rs``), and two files giving one name
stop CoverM; every genome gets a row (zeros are printed unless ``--no-zeros``), plus ``unmapped`` when
relative abundance is asked for. Its numbers are made up; only which genomes are rows is tested.
"""

import csv
import json
import os
import subprocess
import sys
from pathlib import Path

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]
OPERATIONS = ROOT / "workflow/scripts/mag/operations.py"
DELIVER = ROOT / "workflow/scripts/integration/mag_deliver.py"

COVERM = r"""#!/usr/bin/env python3
import os, sys
from pathlib import Path

args = sys.argv[1:]
assert args[0] == "genome", args
options, key = {}, None
for arg in args[1:]:
    if arg.startswith("-"):
        key = arg
        options.setdefault(key, [])
    else:
        options[key].append(arg)
alias = {"-f": "--genome-fasta-files", "-d": "--genome-fasta-directory", "-x": "--genome-fasta-extension"}
options = {alias.get(k, k): v for k, v in options.items()}
files = options.get("--genome-fasta-files")
directory = options.get("--genome-fasta-directory")
if files is not None and directory is not None:
    sys.exit("error: --genome-fasta-files cannot be used with --genome-fasta-directory")
if directory is not None:
    extension = options.get("--genome-fasta-extension", ["fna"])[0].lstrip(".")
    files = [str(p) for p in Path(directory[0]).iterdir() if p.name.endswith(extension)]
names = []
for path in files:
    cut = path
    for suffix in (".gz", ".bz", ".xz"):
        if suffix in cut:
            cut = cut[: cut.rfind(suffix)]
            break
    name = Path(cut).stem
    if name in names:
        sys.exit(f"The genome name {name} was derived from >1 file")
    names.append(name)
if os.environ.get("STAND_IN_DROP"):
    names = [n for n in names if n != os.environ["STAND_IN_DROP"]]
stoit = Path(options["--coupled"][0]).name
methods = options["--methods"]
header = {"relative_abundance": "Relative Abundance (%)", "mean": "Mean", "covered_fraction": "Covered Fraction"}
lines = ["\t".join(["Genome"] + [f"{stoit} {header[m]}" for m in methods])]
if "relative_abundance" in methods:
    lines.append("\t".join(["unmapped"] + ["10" if m == "relative_abundance" else "NA" for m in methods]))
for name in sorted(names):
    lines.append("\t".join([name] + ["1" for m in methods]))
Path(options["--output-file"][0]).write_text("\n".join(lines) + "\n")
"""


def parameters():
    merged = {}
    for name in ("mag_binning", "mag_quality", "mag_catalog", "mag_abundance", "mag_annotation"):
        merged.update(yaml.safe_load((ROOT / "config/modules" / f"{name}.yaml").read_text()))
    merged.update(id_prefix="example")
    return merged


def genome(path, contig):
    path.write_text(f">{contig}\nACGTACGTAC\n")
    return path


def setup(tmp_path, files=("M001.fa", "M002.fna", "M003.fasta")):
    """inputs.mags with the given files, two read files and the stand-in coverm first on PATH."""
    mags = tmp_path / "mags"
    mags.mkdir()
    for i, name in enumerate(files):
        genome(mags / name, f"contig{i}")
    reads = [tmp_path / "s1_R1.fq", tmp_path / "s1_R2.fq"]
    for path in reads:
        path.write_text("@r\nACGT\n+\nIIII\n")
    config = tmp_path / "effective.json"
    config.write_text(
        json.dumps(
            {
                "parameters": parameters(),
                "samples": ["s1"],
                "reads": {"s1": [str(p) for p in reads]},
                "assemblies": {},
                "representatives_genomes": str(mags),
            }
        )
    )
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    (bin_dir / "coverm").write_text(COVERM)
    (bin_dir / "coverm").chmod(0o755)
    return config


def abundance(tmp_path, config, **env):
    """operations.py abundance as the mag_abundance_sample rule calls it."""
    out = tmp_path / "results/mag_abundance/s1"
    result = subprocess.run(
        [
            sys.executable,
            OPERATIONS,
            "abundance",
            "--config",
            config,
            "--root",
            tmp_path / "work/mag",
            "--out",
            out,
            "--threads",
            "1",
            "--key",
            "s1",
            "--expected",
            out / "abundance.tsv",
        ],
        capture_output=True,
        text=True,
        env=dict(os.environ, PATH=f"{tmp_path / 'bin'}{os.pathsep}{os.environ['PATH']}", **env),
    )
    return result, out / "abundance.tsv"


def test_every_accepted_suffix_is_in_coverms_reference_and_in_the_delivery(tmp_path):
    result, table = abundance(tmp_path, setup(tmp_path))
    assert result.returncode == 0, result.stdout + result.stderr
    long = tmp_path / "results/mag_abundance/mag_abundance.tsv"
    delivered = subprocess.run(
        [
            sys.executable,
            DELIVER,
            "abundance",
            "--inputs",
            json.dumps({"paths": [str(table)]}),
            "--output",
            long,
            "--provenance",
            tmp_path / "results/mag_abundance/mag_abundance.provenance.json",
        ],
        capture_output=True,
        text=True,
    )
    assert delivered.returncode == 0, delivered.stderr
    with long.open() as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    # Before the fix only M001 (the one .fa file) was in CoverM's reference and in the long table.
    assert {r["mag_id"] for r in rows} == {"M001", "M002", "M003", "unmapped"}
    assert {r["sample_id"] for r in rows} == {"s1"}
    assert len([r for r in rows if r["mag_id"] == "M002"]) == len(parameters()["methods"])
    # The genome list of bins() is what CoverM was given, file by file.
    command = next(line for line in result.stdout.splitlines() if line.startswith("+ coverm"))
    assert "--genome-fasta-directory" not in command and "--genome-fasta-extension" not in command
    for name in ("M001.fa", "M002.fna", "M003.fasta"):
        assert str(tmp_path / "mags" / name) in command


def test_a_table_that_misses_a_listed_genome_is_not_published(tmp_path):
    result, table = abundance(tmp_path, setup(tmp_path), STAND_IN_DROP="M003")
    assert result.returncode != 0
    assert "M003" in result.stderr and "CoverM" in result.stderr
    assert not table.exists()


@pytest.mark.parametrize("files", [("M001.fa", "M001.fna"), ("unmapped.fa", "M002.fa")])
def test_genome_names_must_be_distinct_and_not_coverms_unmapped_row(tmp_path, files):
    result, table = abundance(tmp_path, setup(tmp_path, files))
    assert result.returncode != 0
    assert "genome name" in result.stderr and not table.exists()
    assert "+ coverm" not in result.stdout  # refused before CoverM runs
