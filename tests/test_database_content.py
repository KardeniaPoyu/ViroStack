"""Content validity, computed record counts, and fast/full receipt verification."""

from __future__ import annotations

import gzip
import importlib.util
import os
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "workflow/scripts"))
MANAGE = ROOT / "workflow/scripts/databases/manage.py"
_spec = importlib.util.spec_from_file_location("database_manager_content", MANAGE)
manager = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(manager)

HTML = b"<!DOCTYPE html>\n<html><body>404 Not Found</body></html>\n"
HMM = b"HMMER3/f [3.3 | Nov 2019]\nNAME  a\n//\nHMMER3/f [3.3 | Nov 2019]\nNAME  b\n//\n"


def spec(*patterns: str, **extra) -> dict:
    return {"version": "1", "expected": list(patterns), **extra}


def test_html_page_saved_as_data_is_rejected(tmp_path: Path) -> None:
    (tmp_path / "models.hmm").write_bytes(HTML)
    with pytest.raises(manager.ResourceError, match=r"models\.hmm.*HTML"):
        manager.validate_resource(tmp_path, spec("models.hmm"), "x")
    (tmp_path / "table.tsv").write_bytes(b"\n  <HTML>error")
    (tmp_path / "models.hmm").unlink()
    with pytest.raises(manager.ResourceError, match=r"table\.tsv.*HTML"):
        manager.validate_resource(tmp_path, spec("table.tsv"), "x", hash_files=False)


def test_truncated_and_fake_gzip_are_rejected(tmp_path: Path) -> None:
    good = gzip.compress(b">a\nMK\n" * 20000)
    (tmp_path / "seqs.faa.gz").write_bytes(good[: len(good) // 2])
    with pytest.raises(manager.ResourceError, match=r"seqs\.faa\.gz.*truncated"):
        manager.validate_resource(tmp_path, spec("seqs.faa.gz"), "x")
    (tmp_path / "seqs.faa.gz").write_bytes(HTML)
    with pytest.raises(manager.ResourceError, match="HTML"):
        manager.validate_resource(tmp_path, spec("seqs.faa.gz"), "x")
    (tmp_path / "seqs.faa.gz").write_bytes(b"plain text, not gzip")
    with pytest.raises(manager.ResourceError, match="not gzip"):
        manager.validate_resource(tmp_path, spec("seqs.faa.gz"), "x")


def test_bad_hmm_magic_and_incomplete_pressed_index(tmp_path: Path) -> None:
    (tmp_path / "m.hmm").write_bytes(b"NAME not-an-hmm\n")
    with pytest.raises(manager.ResourceError, match="HMMER3"):
        manager.validate_resource(tmp_path, spec("m.hmm"), "x")
    (tmp_path / "m.hmm").write_bytes(HMM)
    (tmp_path / "m.hmm.h3f").write_bytes(b"x")
    with pytest.raises(manager.ResourceError, match="h3i"):
        manager.validate_resource(tmp_path, spec("m.hmm"), "x")
    for suffix in (".h3i", ".h3m", ".h3p"):
        (tmp_path / ("m.hmm" + suffix)).write_bytes(b"x")
    assert manager.validate_resource(tmp_path, spec("m.hmm"), "x")["records_observed"] == {"m.hmm": 2}


def test_unpressed_hmm_fails_when_registry_builds_an_index(tmp_path: Path) -> None:
    (tmp_path / "m.hmm").write_bytes(HMM)
    declared = spec("m.hmm", builder="hmmpress", build_output="m.hmm")
    with pytest.raises(manager.ResourceError, match="hmmpress"):
        manager.validate_resource(tmp_path, declared, "x")


def test_blast_index_set_must_be_complete(tmp_path: Path) -> None:
    for suffix in (".nsq", ".nin"):
        (tmp_path / ("db" + suffix)).write_bytes(b"x")
    with pytest.raises(manager.ResourceError, match=r"db\.nhr"):
        manager.validate_resource(tmp_path, spec("db.nsq"), "x")
    (tmp_path / "db.nhr").write_bytes(b"x")
    assert manager.validate_resource(tmp_path, spec("db.nsq"), "x")["files"]


def test_counts_are_computed_into_the_receipt(tmp_path: Path) -> None:
    (tmp_path / "a.faa").write_text(">1\nMK\n>2\nMK\n>3\nMK")
    (tmp_path / "b.fna.gz").write_bytes(gzip.compress(b">x\nAC\n>y\nAC\n"))
    (tmp_path / "t.tsv").write_text("id\tname\n1\ta\n2\tb\n\n")
    (tmp_path / "m.hmm").write_bytes(HMM)
    receipt = manager.validate_resource(tmp_path, spec("*.faa", "*.gz", "*.tsv", "*.hmm"), "x")
    assert receipt["records_observed"] == {"a.faa": 3, "b.fna.gz": 2, "t.tsv": 2, "m.hmm": 2}
    quick = manager.validate_resource(tmp_path, spec("*.faa"), "x", hash_files=False)
    assert "records_observed" not in quick


def test_record_floor_rejects_a_filtered_library(tmp_path: Path) -> None:
    (tmp_path / "a.faa").write_text(">1\nMK\n>2\nMK\n")
    with pytest.raises(manager.ResourceError, match=r"2 records.*min_records 5"):
        manager.validate_resource(tmp_path, spec("a.faa", min_records={"a.faa": 5}), "x")
    with pytest.raises(manager.ResourceError, match="expected_records 3"):
        manager.validate_resource(tmp_path, spec("a.faa", expected_records={"a.faa": 3}), "x")
    assert manager.validate_resource(tmp_path, spec("a.faa", min_records={"a.faa": 2}), "x")


def registered(tmp_path: Path) -> tuple[Path, dict]:
    db = tmp_path / "db"
    db.mkdir()
    (db / "a.faa").write_text(">1\nMKWV\n")
    (db / "b.faa").write_text(">2\nMKWV\n")
    return db, manager.validate_resource(db, spec("*.faa"), "x")


def test_fast_check_detects_size_and_membership_without_hashing(tmp_path: Path, monkeypatch) -> None:
    from databases import receipt_check

    db, receipt = registered(tmp_path)
    monkeypatch.setattr(receipt_check, "sha256_file", lambda path: pytest.fail("fast check hashed bytes"))
    assert receipt_check.verify_against_receipt(db, receipt) == []
    (db / "a.faa").write_text(">1\nMKWVMKWV\n")
    (db / "new.faa").write_text(">3\nM\n")
    problems = receipt_check.verify_against_receipt(db, receipt)
    assert any("size changed: a.faa" in item for item in problems)
    assert any("added" in item and "new.faa" in item for item in problems)


def test_same_size_change_needs_full_check_or_moved_mtime(tmp_path: Path) -> None:
    from databases import receipt_check

    db, receipt = registered(tmp_path)
    target = db / "a.faa"
    info = target.stat()
    target.write_text(">1\nMKWW\n")
    os.utime(target, ns=(info.st_atime_ns, info.st_mtime_ns))
    assert receipt_check.verify_against_receipt(db, receipt) == []
    assert receipt_check.verify_against_receipt(db, receipt, full=True) == ["content changed: a.faa"]
    os.utime(target, ns=(info.st_atime_ns, info.st_mtime_ns + 5_000_000_000))
    assert receipt_check.verify_against_receipt(db, receipt) == ["content changed: a.faa"]


def test_touched_but_identical_file_is_accepted_after_a_targeted_rehash(tmp_path: Path) -> None:
    from databases import receipt_check

    db, receipt = registered(tmp_path)
    os.utime(db / "a.faa", ns=(1, 1))
    assert receipt_check.verify_against_receipt(db, receipt) == []


def test_verify_command_reports_counts_and_full_mode(tmp_path: Path, capsys) -> None:
    db, receipt = registered(tmp_path)
    receipt_path = tmp_path / "r" / "x.json"
    manager.write_receipt(receipt, receipt_path)
    argv = ["verify", "--resource", "checkv", "--receipt", str(receipt_path), "--full"]
    assert manager.main(argv) == 0
    out = capsys.readouterr().out
    assert '"mode": "full_hash"' in out
    assert '"a.faa": 1' in out
    (db / "a.faa").write_text(">1\nMKWW\n")
    with pytest.raises(SystemExit):
        manager.main(argv)
