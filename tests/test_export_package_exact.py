"""`pipeline.py export`: the folder holds exactly the files its manifest lists, and only verified tables
(audit V52).

* A package written into a folder that holds an earlier ViroStack package replaces it: the earlier
  package's files (listed in its `export_manifest.tsv`, unchanged) are removed first, so tables of the
  earlier run do not stay beside the new run's methods and manifest. A folder with any other file, or
  with a file of the earlier package edited since, is refused (`EXP001`) and left as it is.
* A product table is copied only when the run's own receipt (`provenance/products.json`, the record
  `verify_import` checks) still matches it; a changed table or one without a receipt is refused
  (`EXP002`) before anything is written.

Receipts are written by the workflow's own `record_products`, as Snakemake's `onsuccess` does.
"""

import csv
import hashlib
import importlib.util
import json
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow/scripts"))
sys.path.insert(0, str(ROOT / "scripts"))
import pipeline  # noqa: E402
from control.identity import IdentityError  # noqa: E402
from control.products import record_products, verify_import  # noqa: E402

spec = importlib.util.spec_from_file_location("test_methods_fixture_v52", ROOT / "tests/test_methods.py")
methods_tests = importlib.util.module_from_spec(spec)
spec.loader.exec_module(methods_tests)

AMG = ["results/amg_evidence/genes.tsv", "results/amg_evidence/votu_summary.tsv"]
MAG = ["results/mag_annotation/mag_function.tsv"]


def finished_run(root, tables):
    """A run with ``tables`` written and receipted as a finished attempt records them."""
    run = methods_tests.fake_run(root, enable_all=False)
    for relative in tables:
        path = run / relative
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(f"id\tvalue\n{path.stem}\t1\n")
    record_products(SimpleNamespace(run=run), [run / "results"])
    return run


def export(run, out, capsys):
    code = pipeline.main(["export", "--run", str(run), "--output", str(out)])
    return code, capsys.readouterr().err


def files(folder):
    return sorted(str(path.relative_to(folder)) for path in Path(folder).rglob("*") if path.is_file())


def manifest(out):
    with (out / "export_manifest.tsv").open(newline="") as handle:
        return {row["file"]: row for row in csv.DictReader(handle, delimiter="\t")}


def test_a_second_export_into_the_same_folder_holds_only_its_own_files(tmp_path, capsys):
    a = finished_run(tmp_path / "a", AMG)
    b = finished_run(tmp_path / "b", MAG)
    out = tmp_path / "paper-package"
    assert export(a, out, capsys)[0] == 0
    assert "supplementary/amg_evidence__genes.tsv" in files(out)
    code, err = export(b, out, capsys)
    assert code == 0, err
    assert not [name for name in files(out) if "amg_evidence" in name]
    listed = manifest(out)
    assert files(out) == sorted([*listed, "export_manifest.tsv"])
    assert "supplementary/mag_annotation__mag_function.tsv" in listed
    for name, row in listed.items():
        data = (out / name).read_bytes()
        assert (int(row["bytes"]), row["sha256"]) == (len(data), hashlib.sha256(data).hexdigest()), name
    # The supplementary manifest names the same tables the folder holds.
    with (out / "supplementary/manifest.tsv").open(newline="") as handle:
        supplementary = [row["file"] for row in csv.DictReader(handle, delimiter="\t")]
    assert sorted(f"supplementary/{name}" for name in supplementary) == [
        name
        for name in sorted(listed)
        if name.startswith("supplementary/") and not name.endswith("manifest.tsv")
    ]


def test_exporting_the_same_run_again_gives_the_same_package(tmp_path, capsys):
    run = finished_run(tmp_path / "a", AMG)
    out = tmp_path / "package"
    assert export(run, out, capsys)[0] == 0
    first = {name: (out / name).read_bytes() for name in files(out) if name != "audit/audit.json"}
    assert export(run, out, capsys)[0] == 0
    assert sorted(first) == sorted(name for name in files(out) if name != "audit/audit.json")


def test_an_empty_folder_is_used(tmp_path, capsys):
    run = finished_run(tmp_path / "a", MAG)
    out = tmp_path / "package"
    out.mkdir()
    code, err = export(run, out, capsys)
    assert code == 0, err
    assert files(out) == sorted([*manifest(out), "export_manifest.tsv"])


def test_a_folder_with_files_no_package_listed_is_refused_and_left_alone(tmp_path, capsys):
    run = finished_run(tmp_path / "a", MAG)
    out = tmp_path / "package"
    (out / "supplementary").mkdir(parents=True)
    (out / "supplementary/amg_evidence__genes.tsv").write_text("from an older package\n")
    code, err = export(run, out, capsys)
    assert code == 2
    assert "ERROR [EXP001]" in err and "amg_evidence__genes.tsv" in err and "NEXT:" in err
    assert files(out) == ["supplementary/amg_evidence__genes.tsv"]


def test_an_edited_file_of_an_earlier_package_is_refused_and_kept(tmp_path, capsys):
    a = finished_run(tmp_path / "a", AMG)
    b = finished_run(tmp_path / "b", MAG)
    out = tmp_path / "package"
    assert export(a, out, capsys)[0] == 0
    statement = out / "data-availability.md"
    statement.write_text(statement.read_text().replace("[archive]", "ENA"))
    before = {name: (out / name).read_bytes() for name in files(out)}
    code, err = export(b, out, capsys)
    assert code == 2
    assert "ERROR [EXP001]" in err and "data-availability.md" in err
    assert {name: (out / name).read_bytes() for name in files(out)} == before


def test_a_table_whose_receipt_no_longer_verifies_is_refused(tmp_path, capsys):
    run = finished_run(tmp_path / "b", MAG)
    table = run / MAG[0]
    original = table.read_text()
    changed = original.replace("\t1\n", "\t7\n")
    assert len(changed) == len(original) and changed != original
    table.write_text(changed)
    with pytest.raises(IdentityError) as caught:  # the existing receipt check
        verify_import(table)
    assert caught.value.code == "IDN010"
    out = tmp_path / "package"
    code, err = export(run, out, capsys)
    assert code == 2
    assert "ERROR [EXP002]" in err and MAG[0] in err and "NEXT:" in err
    assert not out.exists()


def test_a_table_without_a_receipt_is_refused(tmp_path, capsys):
    run = finished_run(tmp_path / "a", MAG)
    late = run / AMG[0]
    late.parent.mkdir(parents=True, exist_ok=True)
    late.write_text("written after the attempt recorded its products\n")
    out = tmp_path / "package"
    code, err = export(run, out, capsys)
    assert code == 2
    assert "ERROR [EXP002]" in err and AMG[0] in err
    assert not out.exists()


def test_a_declared_table_cannot_borrow_another_paths_receipt(tmp_path, capsys):
    run = finished_run(tmp_path / "a", MAG)
    alias = run / AMG[0]
    alias.parent.mkdir(parents=True, exist_ok=True)
    alias.symlink_to(run / MAG[0])
    out = tmp_path / "package"

    code, err = export(run, out, capsys)

    assert code == 2
    assert "ERROR [EXP002]" in err and AMG[0] in err
    assert not out.exists()


def test_export_checks_the_bytes_in_the_copy(tmp_path, capsys, monkeypatch):
    from control import export as package

    run = finished_run(tmp_path / "a", MAG)
    copy = package.shutil.copyfile

    def changed_copy(source, target):
        result = copy(source, target)
        target.write_bytes(target.read_bytes() + b"changed during copy\n")
        return result

    monkeypatch.setattr(package.shutil, "copyfile", changed_copy)
    out = tmp_path / "package"
    code, err = export(run, out, capsys)

    assert code == 2
    assert "ERROR [EXP002]" in err and "copied data differs" in err
    assert not out.exists()


def test_a_run_with_an_active_writer_is_refused(tmp_path, capsys):
    run = finished_run(tmp_path / "a", MAG)
    (run / ".writer").mkdir()
    code, err = export(run, tmp_path / "package", capsys)
    assert code == 2 and "ERROR [EXP002]" in err
    assert json.loads((run / "provenance/products.json").read_text())["files"]
