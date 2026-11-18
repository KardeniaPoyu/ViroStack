"""Paired FASTQ intake: mate markers are checked and names are sampled across the whole file (audit V21)."""

import gzip
import os
import sys
from pathlib import Path
from types import SimpleNamespace

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow/scripts"))
from control import intake  # noqa: E402
from control.statcache import StatCache  # noqa: E402

OLD = 1_600_000_000


def fastq(names: list[str], comment: str = "") -> bytes:
    return "".join(f"@{name}{comment}\nACGT\n+\nIIII\n" for name in names).encode()


def write(path: Path, data: bytes) -> Path:
    path.write_bytes(gzip.compress(data))
    os.utime(path, (OLD, OLD))
    return path


def errors(tmp_path: Path, first: bytes, second: bytes):
    row = {
        "read1": str(write(tmp_path / "s_1.fq.gz", first)),
        "read2": str(write(tmp_path / "s_2.fq.gz", second)),
    }
    ctx = SimpleNamespace(
        project=tmp_path / "project",
        input_paths={Path(row["read1"]), Path(row["read2"])},
        sample_rows={"s1": {"sample": "s1", **row}},
    )
    return intake.intake_errors(ctx)


NAMES = [f"r{i}" for i in range(50)]


def test_correct_pairs_pass_with_slash_and_casava_markers(tmp_path):
    assert errors(tmp_path, fastq([f"{n}/1" for n in NAMES]), fastq([f"{n}/2" for n in NAMES])) == []
    assert errors(tmp_path, fastq(NAMES, " 1:N:0:ACGT"), fastq(NAMES, " 2:N:0:ACGT")) == []


def test_swapped_slash_marked_files_are_refused(tmp_path):
    found = errors(tmp_path, fastq([f"{n}/2" for n in NAMES]), fastq([f"{n}/1" for n in NAMES]))
    assert [item.code for item in found] == ["INT003"]
    assert "swapped" in str(found[0]) and "s_1.fq.gz" in str(found[0])


def test_swapped_casava_marked_files_are_refused(tmp_path):
    found = errors(tmp_path, fastq(NAMES, " 2:N:0:A"), fastq(NAMES, " 1:N:0:A"))
    assert [item.code for item in found] == ["INT003"] and "swapped" in str(found[0])


def test_files_without_markers_are_compared_by_name_only(tmp_path):
    assert errors(tmp_path, fastq(NAMES), fastq(NAMES)) == []
    shifted = NAMES[:3] + ["x"] + NAMES[4:]
    found = errors(tmp_path, fastq(NAMES), fastq(shifted))
    assert [item.code for item in found] == ["INT003"] and "record 4" in str(found[0])


def test_read1_given_twice_is_refused(tmp_path):
    data = fastq([f"{n}/1" for n in NAMES])
    found = errors(tmp_path, data, data)
    assert [item.code for item in found] == ["INT003"]
    assert "read2" in str(found[0]) and "mate-1 marker at record 1" in str(found[0])


def test_a_wrong_mate_after_the_first_record_is_found(tmp_path):
    first = [f"{n}/1" for n in NAMES]
    first[20] = "r20/2"
    found = errors(tmp_path, fastq(first), fastq([f"{n}/2" for n in NAMES]))
    assert [item.code for item in found] == ["INT003"] and "record 21" in str(found[0])


MANY = [f"m{i}" for i in range(5000)]


def test_names_are_compared_in_the_middle_of_large_files(tmp_path):
    # 5000 records: the first and last 1000 agree; a record in between differs. The spread sample
    # keeps every 8th record (at most 1000), so record 2401 (index 2400) is compared.
    second = list(MANY)
    second[2400] = "other"
    found = errors(tmp_path, fastq(MANY, " 1:N:0:A"), fastq(second, " 2:N:0:A"))
    assert [item.code for item in found] == ["INT003"] and "record 2401" in str(found[0])


def test_a_wrong_mate_in_the_middle_is_found(tmp_path):
    first = [f"{n}/1" for n in MANY]
    first[2400] = "m2400/2"
    found = errors(tmp_path, fastq(first), fastq([f"{n}/2" for n in MANY]))
    assert [item.code for item in found] == ["INT003"] and "record 2401" in str(found[0])


def test_the_spread_sample_does_not_depend_on_chunking():
    data = fastq(MANY)
    reference = intake.StrideSample(1000)
    reference.feed(data)
    assert len(reference.kept) <= 1000 and sorted(reference.kept)[:3] == [0, 8, 16]
    for size in (7, 1000, 65536):
        sample = intake.StrideSample(1000)
        for start in range(0, len(data), size):
            sample.feed(data[start : start + size])
        assert sample.kept == reference.kept
    assert reference.kept[2400] == b"@m2400"


def test_facts_cached_before_the_mate_check_are_read_again(tmp_path, monkeypatch):
    first = write(tmp_path / "s_1.fq.gz", fastq([f"{n}/2" for n in NAMES]))
    second = write(tmp_path / "s_2.fq.gz", fastq([f"{n}/1" for n in NAMES]))
    cache = StatCache(tmp_path / "project" / intake.INTAKE_DIR)
    stale = {"records": 50, "head": NAMES, "tail": NAMES, "mate": "", "md5": None}
    cache.put(first, stale)
    cache.put(second, stale)
    ctx = SimpleNamespace(
        project=tmp_path / "project",
        input_paths={first, second},
        sample_rows={"s1": {"sample": "s1", "read1": str(first), "read2": str(second)}},
    )
    found = intake.intake_errors(ctx)
    assert [item.code for item in found] == ["INT003"] and "swapped" in str(found[0])


def test_line_lookup_matches_a_plain_split_for_uneven_lines():
    import random

    generator = random.Random(7)
    lines = [b"x" * generator.randint(0, 300) for _ in range(5000)]
    text = b"\n".join(lines) + b"\n"
    for numbers in ([0], [0, 1, 2], sorted(generator.sample(range(5000), 40)), list(range(0, 5000, 2))):
        assert list(intake.line_starts(text, len(lines), numbers)) == [lines[n] for n in numbers]
