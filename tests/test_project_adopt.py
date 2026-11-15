"""`pipeline.py adopt`: an existing folder gains the project files; nothing in it moves."""

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow/scripts"))
sys.path.insert(0, str(ROOT / "scripts"))
import pipeline  # noqa: E402


def messy_folder(tmp_path):
    folder = tmp_path / "old-study"
    (folder / "raw/lane1").mkdir(parents=True)
    for name in ("A_R1.fastq.gz", "A_R2.fastq.gz"):
        (folder / "raw/lane1" / name).write_bytes(b"reads")
    (folder / "assemblies").mkdir()
    (folder / "assemblies/A.contigs.fa").write_text(">c\nACGT\n")
    (folder / "results_2024").mkdir()
    (folder / "results_2024/table.tsv").write_text("x\ty\n")
    return folder


def snapshot(folder):
    return {path: path.read_bytes() for path in folder.rglob("*") if path.is_file()}


def test_adopt_writes_missing_files_and_a_report_without_touching_data(tmp_path, capsys):
    folder = messy_folder(tmp_path)
    before = snapshot(folder)
    assert pipeline.main(["adopt", "--project", str(folder)]) == 0
    after = snapshot(folder)
    assert all(after[path] == data for path, data in before.items())  # nothing moved or changed
    assert (folder / "configs/default/config.yaml").is_file() and (folder / ".gitignore").is_file()
    report = (folder / "ADOPT-REPORT.md").read_text()
    assert "raw/lane1/A_R1.fastq.gz" in report and "assemblies/A.contigs.fa" in report
    assert f"intake scan {folder / 'raw/lane1'}" in report
    capsys.readouterr()
    assert pipeline.main(["adopt", "--project", str(folder)]) == 0  # again: keeps the configuration
    assert "nothing (all files existed)" in (folder / "ADOPT-REPORT.md").read_text()


def test_adopt_needs_an_existing_folder(tmp_path, capsys):
    assert pipeline.main(["adopt", "--project", str(tmp_path / "missing")]) == 2
    assert "ERROR [PRJ005]" in capsys.readouterr().err
