"""`intake scan` proposes a sample table from a delivery; `intake build` merges units and writes it."""

import csv
import gzip
import hashlib
import json
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow/scripts"))
from control.config import ConfigError  # noqa: E402
from control.intake_scan import build, parse_name, scan, write_proposal  # noqa: E402


def fastq(path, reads, mate):
    path.parent.mkdir(parents=True, exist_ok=True)
    text = "".join(f"@{name} {mate}:N:0:1\nACGT\n+\nIIII\n" for name in reads)
    path.write_bytes(gzip.compress(text.encode()))
    return hashlib.md5(path.read_bytes()).hexdigest()


def delivery(tmp_path):
    first, second = tmp_path / "batch1", tmp_path / "batch2"
    sums = {}
    for lane in ("L001", "L002"):
        for mate in ("1", "2"):
            name = f"A_S1_{lane}_R{mate}_001.fastq.gz"
            sums[name] = fastq(first / name, [f"a{lane}"], mate)
    for folder in (first, second):
        for mate in ("1", "2"):
            fastq(folder / f"B.R{mate}.clean.fq.gz", [f"b{folder.name}"], mate)
    fastq(first / "C_1.fq.gz", ["c"], "1")
    (first / "md5.txt").write_text("".join(f"{digest}  ./{name}\n" for name, digest in sums.items()))
    return [first, second]


def test_names_are_parsed_without_guessing_groups():
    assert parse_name("H_FM5_S12_L002_R1_001.fastq.gz") == ("H_FM5", "1", "L002")
    assert parse_name("H_FM5.R2.raw.fastq.gz") == ("H_FM5", "2", "")
    assert parse_name("Soil_2_1.fq.gz") == ("Soil_2", "1", "")


def test_scan_proposes_units_and_lists_every_ambiguity(tmp_path):
    proposal = scan(delivery(tmp_path))
    units = {(unit["sample"], unit["unit"]) for unit in proposal.units}
    assert units == {("A", "L001"), ("A", "L002"), ("B", "batch1"), ("B", "batch2")}
    text = "\n".join(proposal.ambiguities)
    assert "C_1.fq.gz" in text and "no partner" in text
    assert "A: 2 units" in text and "B: 2 units" in text
    a_unit = next(unit for unit in proposal.units if unit["sample"] == "A")
    assert (
        len(a_unit["read1_md5"]) == 32
        and "no provider md5" in next(u for u in proposal.units if u["sample"] == "B")["notes"]
    )
    written = write_proposal(proposal, delivery(tmp_path / "again"), tmp_path / "intake/b1")
    assert [path.name for path in written] == ["units.tsv", "report.md"]
    with pytest.raises(ConfigError):
        write_proposal(proposal, [], tmp_path / "intake/b1")


def test_build_merges_units_in_order_with_a_receipt(tmp_path):
    project = tmp_path / "project"
    out = tmp_path / "intake"
    write_proposal(scan(delivery(tmp_path)), [], out)
    lines = build(out / "units.tsv", project, project / "samples.tsv")
    assert any("A: 2 units merged" in line for line in lines)
    receipt = json.loads((project / "inputs/A/merge.json").read_text())
    merged = Path(receipt["read1"]["output"]).read_bytes()
    sources = [Path(item["path"]).read_bytes() for item in receipt["read1"]["sources"]]
    assert merged == b"".join(sources) and gzip.decompress(merged).count(b"@") == 2
    assert hashlib.md5(merged).hexdigest() == receipt["read1"]["md5"]
    rows = {row["sample"]: row for row in csv.DictReader((project / "samples.tsv").open(), delimiter="\t")}
    assert set(rows) == {"A", "B"} and rows["A"]["read1_md5"] == receipt["read1"]["md5"]
    with pytest.raises(ConfigError):
        build(out / "units.tsv", project, project / "samples.tsv")


def test_provider_md5_mismatch_stops_the_merge(tmp_path):
    folders = delivery(tmp_path)
    md5 = folders[0] / "md5.txt"
    md5.write_text(md5.read_text().replace(md5.read_text()[:32], "0" * 32, 1))
    out = tmp_path / "intake"
    write_proposal(scan(folders), [], out)
    with pytest.raises(ConfigError) as error:
        build(out / "units.tsv", tmp_path / "project", tmp_path / "project/samples.tsv")
    assert error.value.code == "INT004"
