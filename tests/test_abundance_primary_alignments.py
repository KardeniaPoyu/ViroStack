"""breadth_filtered counts the primary alignment of each read only (audit V04, decision B3-D3).

`samtools idxstats` reads its counts from the BAM index, which counts every mapped record, and
`samtools coverage` keeps supplementary records by default. A read with a supplementary alignment
on a second vOTU was counted on both (audit case: counts 1:1 became 1:2, TPM 50:50 became 33:67).
The end-to-end tests map with a stand-in `bwa` that writes a fixed SAM and run the real samtools
(skipped where samtools is not installed); the contract tests need no tool.
"""

from __future__ import annotations

import importlib.util
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
MAP = ROOT / "workflow/scripts/abundance/map_reads.py"
SCRIPT = ROOT / "workflow/scripts/abundance/breadth_filtered.py"
spec = importlib.util.spec_from_file_location("breadth_filtered_primary_under_test", SCRIPT)
bf = importlib.util.module_from_spec(spec)
spec.loader.exec_module(bf)

SAMTOOLS = shutil.which("samtools")
needs_samtools = pytest.mark.skipif(SAMTOOLS is None, reason="samtools is not installed")

A = "ACGT" * 25
B = "TTGCA" * 20
SETTINGS = {"protocol": "bwa_samtools_breadth_filtered"}


def record(name, flag, ref, pos, cigar, seq, *tags):
    return "\t".join([name, str(flag), ref, str(pos), "60", cigar, "*", "0", "0", seq, "I" * len(seq), *tags])


def sam(extra: list[str]) -> str:
    """Two vOTUs of 100 bp. r1 (150 bp) aligns 100 bp to A as its primary record; r2 aligns 95 bp
    to B. Records in `extra` are other alignments of the same reads."""
    header = ["@HD\tVN:1.6\tSO:unsorted", "@SQ\tSN:A\tLN:100", "@SQ\tSN:B\tLN:100"]
    primary = [
        record("r1", 0, "A", 1, "100M50S", A + B[50:], "NM:i:0", "SA:Z:B,51,+,100H50M,60,0;"),
        record("r2", 0, "B", 1, "95M5S", B, "NM:i:0"),
    ]
    return "\n".join(header + primary + extra) + "\n"


# r1's chimeric remainder: a supplementary record on B covering B 51-100 (B 96-100 only by it).
SUPPLEMENTARY = record("r1", 2048, "B", 51, "100H50M", B[50:], "NM:i:0", "SA:Z:A,1,+,100M50S,60,0;")
# r1's second-best whole alignment on B, and a read that did not map.
SECONDARY = record("r1", 256, "B", 1, "100M", B, "NM:i:0")
UNMAPPED = record("r3", 4, "*", 0, "*", A)


def fake_bwa(bins: Path, text: str) -> None:
    (bins / "alignment.sam").write_text(text)
    path = bins / "bwa"
    path.write_text(
        f"#!{sys.executable}\nimport sys\nsys.stdout.write(open({str(bins / 'alignment.sam')!r}).read())\n"
    )
    path.chmod(0o755)


def map_sample(tmp_path: Path, bins: Path, sample: str = "S1") -> Path:
    catalog = tmp_path / "catalog.fna"
    catalog.write_text(f">A\n{A}\n>B\n{B}\n")
    mapping = tmp_path / "mapping" / sample
    command = [
        sys.executable,
        str(MAP),
        "--task",
        "map",
        "--reference",
        str(catalog),
        "--prefix",
        str(catalog),
    ]
    command += ["--read1", "r1.fq", "--read2", "r2.fq", "--sample", sample, "--output", str(tmp_path / "tmp")]
    command += [
        "--work",
        str(tmp_path / "work"),
        "--mapping-output",
        str(mapping),
        "--log",
        str(tmp_path / "map.log"),
    ]
    command += ["--threads", "2", "--settings", json.dumps(SETTINGS)]
    env = dict(os.environ, PATH=str(bins) + os.pathsep + os.environ["PATH"])
    result = subprocess.run(command, capture_output=True, text=True, env=env)
    assert result.returncode == 0, result.stdout + result.stderr + (tmp_path / "map.log").read_text()
    return mapping


def aggregate(tmp_path: Path) -> Path:
    (tmp_path / "samples.tsv").write_text("sample\tread1\tread2\nS1\tr1.fq\tr2.fq\n")
    out = tmp_path / "out"
    command = [sys.executable, str(SCRIPT), "--samples", str(tmp_path / "samples.tsv")]
    command += ["--catalog", str(tmp_path / "catalog.fna"), "--mapping-dir", str(tmp_path / "mapping")]
    command += ["--output", str(out), "--min-reference-coverage-percent", "90"]
    result = subprocess.run(command, capture_output=True, text=True)
    assert result.returncode == 0, result.stdout + result.stderr
    return out


def column(path: Path) -> dict[str, str]:
    lines = path.read_text().splitlines()
    assert lines[0].split("\t") == ["vOTU", "S1"]
    return dict(line.split("\t") for line in lines[1:])


@needs_samtools
@pytest.mark.parametrize(
    "extra",
    [
        pytest.param([SUPPLEMENTARY], id="audit-supplementary"),
        pytest.param([SUPPLEMENTARY, SECONDARY, UNMAPPED], id="all"),
    ],
)
def test_breadth_filtered_counts_one_primary_alignment_per_read(tmp_path, extra):
    bins = tmp_path / "bin"
    bins.mkdir()
    fake_bwa(bins, sam(extra))
    mapping = map_sample(tmp_path, bins)
    out = aggregate(tmp_path)
    # Before the fix (audit case): counts 1:2 and TPM 333333.333333:666666.666667; with the
    # secondary record as well 1:3 and 250000:750000.
    assert column(out / "votu_counts_breadth_filtered.tsv") == {"A": "1.000000", "B": "1.000000"}
    assert column(out / "unfiltered/votu_raw_mapped_reads.tsv") == {"A": "1.000000", "B": "1.000000"}
    assert column(out / "votu_tpm.tsv") == {"A": "500000.000000", "B": "500000.000000"}
    # RPKM: 1 read x 10^9 / (2 retained reads x 100 bp).
    assert column(out / "votu_rpkm.tsv") == {"A": "5000000.000000", "B": "5000000.000000"}
    # B is covered at 1-95 by r2; the supplementary record alone covered 96-100 (breadth 100,
    # depth (95 + 50) / 100 = 1.45 before the fix).
    assert column(out / "votu_reference_breadth_percent.tsv") == {"A": "100.000000", "B": "95.000000"}
    assert column(out / "votu_mean_depth.tsv") == {"A": "1.000000", "B": "0.950000"}
    summary = (out / "sample_mapping_summary.tsv").read_text().splitlines()[1].split("\t")
    assert summary[:5] == ["S1", "2", "2", "2", "2"]
    record_ = json.loads((mapping / "status.json").read_text())
    assert record_["counted_records"] == "primary"
    assert set(record_["excluded_flags"].split(",")) >= {"UNMAP", "SECONDARY", "SUPPLEMENTARY"}
    assert json.loads((out / "status.json").read_text())["counted_records"] == "primary"
    # flagstat still reports every record, so the excluded alignments stay visible.
    flagstat = (mapping / "flagstat.txt").read_text()
    assert "1 + 0 supplementary" in flagstat
    assert ("1 + 0 secondary" in flagstat) == (SECONDARY in extra)


RECORDER = """import json, pathlib, sys
args = sys.argv[1:]
with open({log!r}, "a") as handle:
    handle.write(json.dumps([pathlib.Path(sys.argv[0]).name] + args) + "\\n")
if pathlib.Path(sys.argv[0]).name == "bwa":
    print("alignment")
elif args[0] == "sort":
    sys.stdin.read()
    pathlib.Path(args[args.index("-o") + 1]).write_text("bam")
elif args[0] == "index":
    pathlib.Path(args[-1] + ".bai").write_text("bai")
elif args[0] == "view":
    sys.stdout.write("records")
elif args[0] == "idxstats":
    sys.stdin.read()
    print("A\\t100\\t1\\t0\\nB\\t100\\t1\\t0\\n*\\t0\\t0\\t0")
elif args[0] == "coverage":
    print("#rname\\tstartpos\\tendpos\\tnumreads\\tcovbases\\tcoverage\\tmeandepth\\tmeanbaseq\\tmeanmapq")
else:
    print("summary")
"""


def test_samtools_summaries_exclude_secondary_and_supplementary_records(tmp_path):
    """Contract without samtools: the counts come from a filtered stream, coverage gets --ff."""
    bins = tmp_path / "bin"
    bins.mkdir()
    calls = tmp_path / "calls.jsonl"
    for name in ("bwa", "samtools"):
        path = bins / name
        path.write_text(f"#!{sys.executable}\n" + RECORDER.format(log=str(calls)))
        path.chmod(0o755)
    mapping = map_sample(tmp_path, bins)
    argv = [json.loads(line) for line in calls.read_text().splitlines()]
    samtools = [call[1:] for call in argv if call[0] == "samtools"]
    view = [call for call in samtools if call[0] == "view"]
    assert len(view) == 1
    excluded = set(view[0][view[0].index("-F") + 1].split(","))
    assert {"UNMAP", "SECONDARY", "SUPPLEMENTARY"} <= excluded
    assert ["idxstats", "-"] in samtools, "idxstats must count the filtered stream, not the BAM index"
    coverage = [call for call in samtools if call[0] == "coverage"]
    assert len(coverage) == 1 and set(coverage[0][coverage[0].index("--ff") + 1].split(",")) == excluded
    flagstat = [call for call in samtools if call[0] == "flagstat"]
    assert len(flagstat) == 1 and "-F" not in flagstat[0]
    record_ = json.loads((mapping / "status.json").read_text())
    assert record_["counted_records"] == "primary"
    assert set(record_["excluded_flags"].split(",")) == excluded


def test_mapping_written_before_the_fix_is_refused(tmp_path):
    (tmp_path / "samples.tsv").write_text("sample\nS1\n")
    (tmp_path / "catalog.fna").write_text(f">A\n{A}\n")
    folder = tmp_path / "mapping" / "S1"
    folder.mkdir(parents=True)
    (folder / "idxstats.tsv").write_text("A\t100\t2\t0\n*\t0\t0\t0\n")
    header = "#rname\tstartpos\tendpos\tnumreads\tcovbases\tcoverage\tmeandepth\tmeanbaseq\tmeanmapq"
    (folder / "coverage.tsv").write_text(f"{header}\nA\t1\t100\t2\t100\t100\t1.5\t40\t60\n")
    (folder / "status.json").write_text(json.dumps({"state": "succeeded"}))
    with pytest.raises(ValueError, match="counted_records: primary"):
        bf.aggregate(
            str(tmp_path / "samples.tsv"),
            str(tmp_path / "catalog.fna"),
            tmp_path / "mapping",
            tmp_path / "out",
            90.0,
        )
    (folder / "status.json").write_text(json.dumps({"state": "succeeded", "counted_records": "primary"}))
    assert (
        bf.aggregate(
            str(tmp_path / "samples.tsv"),
            str(tmp_path / "catalog.fna"),
            tmp_path / "mapping",
            tmp_path / "out",
            90.0,
        )
        == "completed"
    )
