"""Read intake check, input hash cache and disk preflight (pitfalls P27, P28, P05, input re-hashing)."""

import gzip
import hashlib
import os
import shutil
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "workflow/scripts"))
from control import intake, preflight, statcache
from control.failures import DISK_FULL_HINT, classify
from control.statcache import cached_content_identity

OLD = 1_600_000_000


def fastq(names: list[str], comment: str = "") -> bytes:
    lines = [f"@{name}{comment}\nACGT\n+\nIIII\n" for name in names]
    return "".join(lines).encode()


def write(path: Path, data: bytes, compress: bool = True) -> Path:
    path.write_bytes(gzip.compress(data) if compress else data)
    os.utime(path, (OLD, OLD))
    return path


def context(tmp_path: Path, row: dict) -> SimpleNamespace:
    paths = {Path(row["read1"]), Path(row["read2"])}
    return SimpleNamespace(
        project=tmp_path / "project",
        run=tmp_path / "project/runs/r1",
        input_paths=paths,
        sample_rows={"s1": {"sample": "s1", **row}},
        work=lambda *parts: str(tmp_path / "project/runs/r1/work/tmp"),
    )


def pair(tmp_path: Path, first: bytes, second: bytes, **extra: str) -> SimpleNamespace:
    row = {
        "read1": str(write(tmp_path / "a_1.fq.gz", first)),
        "read2": str(write(tmp_path / "a_2.fq.gz", second)),
        **extra,
    }
    return context(tmp_path, row)


def codes(ctx: SimpleNamespace) -> list[str]:
    return [item.code for item in intake.intake_errors(ctx)]


NAMES = [f"r{i}" for i in range(50)]


def test_good_pair_passes_with_slash_and_comment_forms(tmp_path):
    first = fastq([f"{name}/1" for name in NAMES])
    second = fastq([f"{name}/2" for name in NAMES])
    assert codes(pair(tmp_path, first, second)) == []
    first = fastq(NAMES, " 1:N:0:ACGT")
    second = fastq(NAMES, " 2:N:0:ACGT")
    assert codes(pair(tmp_path, first, second)) == []


def test_corrupt_and_truncated_gzip_name_file_and_record(tmp_path):
    ctx = pair(tmp_path, fastq(NAMES), fastq(NAMES))
    good = gzip.compress(fastq(NAMES * 200))
    Path(ctx.sample_rows["s1"]["read2"]).write_bytes(good[: len(good) // 2])
    errors = intake.intake_errors(ctx)
    assert [item.code for item in errors] == ["INT001"]
    assert "s1" in str(errors[0]) and "a_2.fq.gz" in str(errors[0]) and "record" in str(errors[0])
    data = bytearray(good)
    data[len(data) // 2] ^= 0xFF
    Path(ctx.sample_rows["s1"]["read2"]).write_bytes(bytes(data))
    assert codes(ctx) == ["INT001"]


def test_unequal_record_counts(tmp_path):
    ctx = pair(tmp_path, fastq(NAMES), fastq(NAMES[:-1]))
    errors = intake.intake_errors(ctx)
    assert [item.code for item in errors] == ["INT002"]
    assert "50" in str(errors[0]) and "49" in str(errors[0])


def test_mismatched_names_report_record_index(tmp_path):
    shifted = NAMES[:7] + ["other"] + NAMES[8:]
    errors = intake.intake_errors(pair(tmp_path, fastq(NAMES), fastq(shifted)))
    assert [item.code for item in errors] == ["INT003"]
    assert "record 8" in str(errors[0])


def test_swapped_mates_are_reported(tmp_path):
    first = fastq(NAMES, " 2:N:0:A")
    second = fastq(NAMES, " 1:N:0:A")
    errors = intake.intake_errors(pair(tmp_path, first, second))
    assert [item.code for item in errors] == ["INT003"]
    assert "swapped" in str(errors[0])


def test_md5_column_is_verified_only_when_present(tmp_path):
    first = fastq(NAMES)
    ctx = pair(tmp_path, first, first)
    raw = Path(ctx.sample_rows["s1"]["read1"]).read_bytes()
    right = hashlib.md5(raw).hexdigest()
    ctx.sample_rows["s1"]["read1_md5"] = right
    assert codes(ctx) == []
    ctx.sample_rows["s1"]["read1_md5"] = "0" * 32
    assert codes(ctx) == ["INT004"]


def test_cache_hit_avoids_rereading_and_mtime_change_rechecks(tmp_path, monkeypatch):
    ctx = pair(tmp_path, fastq(NAMES), fastq(NAMES))
    assert codes(ctx) == []
    reads = []
    original = intake.scan_fastq
    monkeypatch.setattr(intake, "scan_fastq", lambda *args: reads.append(args) or original(*args))
    assert codes(ctx) == []
    assert reads == []
    target = Path(ctx.sample_rows["s1"]["read2"])
    os.utime(target, (OLD + 5, OLD + 5))
    assert codes(ctx) == []
    assert len(reads) == 1
    monkeypatch.setenv(statcache.FORCE_ENV, "1")
    assert codes(ctx) == []
    assert len(reads) == 3


def test_changed_file_is_caught_after_a_cached_pass(tmp_path):
    ctx = pair(tmp_path, fastq(NAMES), fastq(NAMES))
    assert codes(ctx) == []
    target = Path(ctx.sample_rows["s1"]["read2"])
    write(target, fastq(NAMES[:-3]))
    assert codes(ctx) == ["INT002"]


def test_input_hash_is_computed_once_and_rehashed_when_changed(tmp_path, monkeypatch):
    data = write(tmp_path / "in.fq.gz", b"payload")
    calls = []
    original = statcache.file_hash
    monkeypatch.setattr(statcache, "file_hash", lambda path: calls.append(path) or original(path))
    project = tmp_path / "project"
    first = cached_content_identity(data, project)
    assert cached_content_identity(data, project) == first
    assert len(calls) == 1
    data.write_bytes(b"different")
    os.utime(data, (OLD + 9, OLD + 9))
    assert cached_content_identity(data, project) != first
    assert len(calls) == 2
    monkeypatch.setenv(statcache.FORCE_ENV, "1")
    cached_content_identity(data, project)
    assert len(calls) == 3


def test_recent_files_are_not_cached(tmp_path, monkeypatch):
    data = tmp_path / "fresh.bin"
    data.write_bytes(b"x")
    calls = []
    original = statcache.file_hash
    monkeypatch.setattr(statcache, "file_hash", lambda path: calls.append(path) or original(path))
    cached_content_identity(data, tmp_path / "project")
    cached_content_identity(data, tmp_path / "project")
    assert len(calls) == 2


def test_low_disk_refuses_with_code_and_override(tmp_path, monkeypatch):
    ctx = pair(tmp_path, fastq(NAMES), fastq(NAMES))
    usage = shutil.disk_usage(tmp_path)
    low = SimpleNamespace(total=usage.total, used=usage.total, free=1024**3)
    monkeypatch.setattr(preflight.shutil, "disk_usage", lambda path: low)
    errors = preflight.disk_errors(ctx)
    assert [item.code for item in errors] == ["DSK001"]
    assert "GiB" in str(errors[0])
    monkeypatch.setenv(preflight.FLOOR_ENV, "0.5")
    assert preflight.disk_errors(ctx) == []


def test_requirement_scales_with_read_size(tmp_path, monkeypatch):
    ctx = pair(tmp_path, fastq(NAMES), fastq(NAMES))
    monkeypatch.setenv(preflight.FLOOR_ENV, "0")
    monkeypatch.setenv(preflight.FACTOR_ENV, "1000000000")
    assert preflight.required_bytes(ctx) > 1024**3
    monkeypatch.setenv(preflight.FACTOR_ENV, "abc")
    with pytest.raises(Exception, match="VIROME_DISK_FACTOR"):
        preflight.required_bytes(ctx)


def disk_full(tails: dict) -> bool:
    return classify({"message": None, "scheduler_state": None, "log_tails": tails})[0] == "disk"


def test_enospc_in_a_log_tail_is_recognised():
    assert disk_full({"logs/x.log": ["OSError: [Errno 28] No space left on device"]})
    assert disk_full({"logs/x.log": ["Error in R_TempDir"]})
    assert not disk_full({"logs/x.log": ["all fine"], "logs/y.log": None})
    assert "df -h" in DISK_FULL_HINT
