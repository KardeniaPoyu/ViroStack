"""A gzip FASTA reads like its plain copy at every script entry that reads a user's FASTA (audit V37).

`init --catalog` accepts `catalog.fna.gz`, and `check` and `plan` pass it on, but the scripts read the
file as plain text and stopped with UnicodeDecodeError. The fixtures give each entry the same FASTA
twice, plain and gzip-compressed, the way the rule's shell command passes it, and compare the tables
the entry writes byte for byte. A script that hands the FASTA to a tool must hand it the same plain
bytes for either form (and, for a plain input, the same path as before): stand-in `prodigal`, `checkv`
and `bwa` executables record what they were given.
"""

import gzip
import json
import os
import subprocess
import sys
from pathlib import Path

import pytest
import yaml

from retained_summary_test_support import retained_input_args

ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = ROOT / "workflow/scripts"
sys.path.insert(0, str(SCRIPTS))
sys.path.insert(0, str(SCRIPTS / "catalogs"))
from common import fasta  # noqa: E402
from lib import fasta as shared  # noqa: E402
from lib.fasta import read_fasta, sequence_lengths  # noqa: E402

# Lower-case bases, a description, a wrapped sequence and a blank line: the reader's own rules apply
# the same way to both forms.
FASTA = ">v1 first vOTU\nACGTACGTAC\nGTAC\n\n>v2\naaaacccc\n>v3 third\nGGGGTTTTGGGG\n"


def both_forms(directory: Path) -> dict[str, Path]:
    """The same FASTA as `catalog.fna` and `catalog.fna.gz`, each in its own folder."""
    forms = {}
    for form, name in (("plain", "catalog.fna"), ("gzip", "catalog.fna.gz")):
        folder = directory / form
        folder.mkdir()
        path = folder / name
        if form == "gzip":
            path.write_bytes(gzip.compress(FASTA.encode()))
        else:
            path.write_text(FASTA)
        forms[form] = path
    return forms


def run(script: str, *args, env=None) -> None:
    result = subprocess.run(
        [sys.executable, str(SCRIPTS / script), *map(str, args)],
        capture_output=True,
        text=True,
        env=env,
    )
    assert result.returncode == 0, result.stdout + result.stderr


def outputs(folder: Path, names) -> dict[str, bytes]:
    return {name: (folder / name).read_bytes() for name in names}


def test_shared_readers_give_the_same_records_for_both_forms(tmp_path):
    forms = both_forms(tmp_path)
    plain, packed = forms["plain"], forms["gzip"]
    assert (
        fasta(packed)
        == fasta(plain)
        == [
            ("v1", "v1 first vOTU", "ACGTACGTACGTAC"),
            ("v2", "v2", "AAAACCCC"),
            ("v3", "v3 third", "GGGGTTTTGGGG"),
        ]
    )
    assert list(read_fasta(packed)) == list(read_fasta(plain))
    assert sequence_lengths(packed) == sequence_lengths(plain) == {"v1": 14, "v2": 8, "v3": 12}
    with shared.open_fasta(packed) as handle:
        assert handle.read() == FASTA


def test_gzip_is_recognised_by_content_not_by_name(tmp_path):
    named_plain = tmp_path / "catalog.fna"
    named_plain.write_bytes(gzip.compress(FASTA.encode()))
    assert sequence_lengths(named_plain) == {"v1": 14, "v2": 8, "v3": 12}


def test_reader_checks_apply_inside_gzip(tmp_path):
    duplicate = tmp_path / "duplicate.fna.gz"
    duplicate.write_bytes(gzip.compress(b">a\nAC\n>a\nGT\n"))
    with pytest.raises(ValueError, match="Duplicate FASTA ID"):
        fasta(duplicate)
    with pytest.raises(ValueError, match="duplicate FASTA identifier"):
        sequence_lengths(duplicate)


def test_result_summary_entry(tmp_path):
    # The audit's case: build_result_summary with a gzip catalog from `init --catalog`.
    matrices = {}
    for name in ("counts", "tpm", "rpkm", "mean_depth"):
        path = tmp_path / f"{name}.tsv"
        path.write_text("vOTU\tS1\tS2\nv1\t2\t0\nv2\t0\t5\nv3\t1\t1\n")
        matrices[name] = str(path)
    dramv = tmp_path / "dramv.tsv"
    dramv.write_text("scaffold\tko_id\tamg_flags\nv1\tK00001\tM\nv3\t\t\n")
    sources = {**matrices, "dramv": str(dramv)}
    names = ("annotation.tsv", "abundance.tsv", "sources.tsv", "status.json")
    results = {}
    for form, catalog in both_forms(tmp_path).items():
        out = catalog.parent / "out"
        run(
            ROOT / "modules/result_summary/scripts/retained_build.py",
            "--catalog",
            catalog,
            *retained_input_args(sources),
            "--metadata",
            "",
            "--out",
            out,
        )
        results[form] = outputs(out, names)
    assert results["gzip"] == results["plain"]
    assert b"v1\t14\t" in results["plain"]["annotation.tsv"]


def test_breadth_filtered_abundance_entry(tmp_path):
    # Quantification reads the catalog through the same reader (`catalogs/common.py`).
    samples = tmp_path / "samples.tsv"
    samples.write_text("sample\tread1\tread2\nS1\tx\ty\n")
    mapping = tmp_path / "mapping" / "S1"
    mapping.mkdir(parents=True)
    lengths = {"v1": 14, "v2": 8, "v3": 12}
    reads = {"v1": 10, "v2": 0, "v3": 4}
    (mapping / "idxstats.tsv").write_text(
        "".join(f"{name}\t{length}\t{reads[name]}\t0\n" for name, length in lengths.items()) + "*\t0\t0\t0\n"
    )
    coverage = ["#rname\tstartpos\tendpos\tnumreads\tcovbases\tcoverage\tmeandepth\tmeanbaseq\tmeanmapq"]
    for name, length in lengths.items():
        coverage.append(f"{name}\t1\t{length}\t{reads[name]}\t0\t{100 if reads[name] else 0}\t2\t30\t60")
    (mapping / "coverage.tsv").write_text("\n".join(coverage) + "\n")
    (mapping / "status.json").write_text(json.dumps({"state": "succeeded", "counted_records": "primary"}))
    names = (
        "votu_counts_breadth_filtered.tsv",
        "votu_tpm.tsv",
        "votu_rpkm.tsv",
        "votu_mean_depth.tsv",
        "votu_reference_breadth_percent.tsv",
        "sample_mapping_summary.tsv",
        "status.json",
    )
    results = {}
    for form, catalog in both_forms(tmp_path).items():
        out = catalog.parent / "out"
        run(
            "abundance/breadth_filtered.py",
            "--samples",
            samples,
            "--catalog",
            catalog,
            "--mapping-dir",
            tmp_path / "mapping",
            "--output",
            out,
            "--min-reference-coverage-percent",
            "90",
        )
        results[form] = outputs(out, names)
    assert results["gzip"] == results["plain"]


def test_contamination_flags_entry(tmp_path):
    # Flags read the catalog through `lib/fasta.py`, the other shared reader.
    template = yaml.safe_load((ROOT / "modules/contamination_flags/config.yaml").read_text())
    genomad = tmp_path / "genomad.tsv"
    genomad.write_text(
        "seq_name\tchromosome_score\tplasmid_score\tvirus_score\tn_genes\n"
        "v1\t0.1\t0.1\t0.8\t10\nv2\t0.7\t0.1\t0.2\t10\nv3\t0.1\t0.6\t0.3\t10\n"
    )
    results = {}
    for form, catalog in both_forms(tmp_path).items():
        out = catalog.parent / "out"
        run(
            "contamination/flags.py",
            "--catalog",
            catalog,
            "--genomad",
            genomad,
            "--min-ribosomal-genes",
            template["min_ribosomal_protein_genes"],
            "--ribosomal-pattern",
            template["ribosomal_protein_pattern"],
            "--ribosomal-columns",
            *template["ribosomal_protein_columns"],
            "--outdir",
            out,
        )
        results[form] = outputs(out, ("votu_flags.tsv", "status.json"))
    assert results["gzip"] == results["plain"]


# Stand-in tools: each records the bytes and the path of the FASTA it was given, then writes what the
# wrapper checks for. CheckV's table lists the IDs it read, so a gzip stream would fail the wrapper.
FAKE_TOOL = """
import os, shutil, sys
from pathlib import Path

tool, args = sys.argv[1], sys.argv[2:]


def seen(path):
    shutil.copyfile(path, os.environ["FAKE_SEEN"])
    Path(os.environ["FAKE_SEEN"] + ".path").write_text(str(path))


if tool == "prodigal":
    options = dict(zip(args[::2], args[1::2]))
    seen(options["-i"])
    Path(options["-a"]).write_text(">v1_1\\nM\\n")
    for key in ("-d", "-o", "-s"):
        Path(options[key]).write_text("")
elif tool == "checkv":
    source, native = args[1], Path(args[2])
    seen(source)
    ids = [line[1:].split()[0] for line in Path(source).read_text().splitlines() if line.startswith(">")]
    native.mkdir(parents=True)
    rows = "".join(f"{name}\\tMedium-quality\\t60\\t0\\n" for name in ids)
    (native / "quality_summary.tsv").write_text(
        "contig_id\\tcheckv_quality\\tcompleteness\\tcontamination\\n" + rows
    )
    for name in ("complete_genomes.tsv", "contamination.tsv"):
        (native / name).write_text("contig_id\\n")
elif tool == "bwa":
    seen(args[1])
"""


def fake_tools(directory: Path, seen: Path) -> dict:
    folder = directory / "bin"
    folder.mkdir()
    script = folder / "fake_tool.py"
    script.write_text(FAKE_TOOL)
    for tool in ("prodigal", "checkv", "bwa"):
        path = folder / tool
        path.write_text(f'#!/bin/sh\nexec "{sys.executable}" "{script}" {tool} "$@"\n')
        path.chmod(0o755)
    return dict(
        os.environ,
        PATH=f"{folder}{os.pathsep}{os.environ['PATH']}",
        FAKE_SEEN=str(seen),
    )


def tool_runs(tmp_path: Path, script: str, arguments) -> dict[str, tuple[bytes, str]]:
    """For each form: the bytes and the path the tool read."""
    given = {}
    for form, catalog in both_forms(tmp_path).items():
        seen = catalog.parent / "seen.fna"
        env = fake_tools(catalog.parent, seen)
        run(script, *arguments(catalog, catalog.parent), env=env)
        given[form] = (seen.read_bytes(), Path(str(seen) + ".path").read_text())
    return given


def test_gene_prediction_gives_prodigal_plain_text(tmp_path):
    given = tool_runs(
        tmp_path,
        "annotation/genes.py",
        lambda catalog, folder: [
            "--input",
            catalog,
            "--output",
            folder / "genes",
            "--log",
            folder / "log",
        ],
    )
    assert given["gzip"][0] == given["plain"][0] == FASTA.encode()
    # A plain input reaches Prodigal as before: the same path.
    assert given["plain"][1] == str(tmp_path / "plain/catalog.fna")


def test_catalog_quality_gives_checkv_plain_text(tmp_path):
    given = tool_runs(
        tmp_path,
        "summary/catalog_quality.py",
        lambda catalog, folder: [
            "--input",
            catalog,
            "--database",
            folder,
            "--output",
            folder / "out",
            "--work",
            folder / "work",
            "--log",
            folder / "log",
        ],
    )
    assert given["gzip"][0] == given["plain"][0] == FASTA.encode()
    assert given["plain"][1] == str(tmp_path / "plain/catalog.fna")
    tables = [(tmp_path / form / "out/quality_summary.tsv").read_bytes() for form in ("plain", "gzip")]
    assert tables[0] == tables[1]


def test_mapping_index_copies_plain_text(tmp_path):
    given = tool_runs(
        tmp_path,
        "abundance/map_reads.py",
        lambda catalog, folder: [
            "--task",
            "index",
            "--reference",
            catalog,
            "--output",
            folder / "index",
            "--work",
            folder / "work",
            "--log",
            folder / "log",
        ],
    )
    assert given["gzip"][0] == given["plain"][0] == FASTA.encode()
    for form in ("plain", "gzip"):
        assert (tmp_path / form / "index/reference.fna").read_bytes() == FASTA.encode()


def test_tool_input_keeps_a_plain_path_and_decompresses_gzip(tmp_path):
    forms = both_forms(tmp_path)
    assert shared.tool_input(forms["plain"], tmp_path / "staged.fna") == forms["plain"]
    assert not (tmp_path / "staged.fna").exists()
    staged = shared.tool_input(forms["gzip"], tmp_path / "staged.fna")
    assert staged == tmp_path / "staged.fna" and staged.read_bytes() == FASTA.encode()
    assert shared.copy_fasta(forms["plain"], tmp_path / "copy.fna").read_bytes() == FASTA.encode()
