"""Audit of table-building code: silent column mix-ups in extension adapters."""

import importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def _load(relative, name):
    spec = importlib.util.spec_from_file_location(name, ROOT / relative)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_phrog_category_is_read_by_name_not_from_the_colour_column(tmp_path):
    """PHROGs phrog_annot_v4.tsv is `phrog color annot category`; column 2 is a colour code."""
    phrog = _load("workflow/scripts/extensions/phrog_metadata.py", "phrog_metadata_audit")
    source = tmp_path / "phrog_annot_v4.tsv"
    source.write_text(
        "phrog\tcolor\tannot\tcategory\n"
        "1\t#c9c9c9\tterminase large subunit\thead and packaging\n"
        "2\t#ff0000\t-\tunknown function\n"
    )
    table = tmp_path / "out" / "phrog.tsv"
    phrog.normalize(source, table, tmp_path / "out" / "manifest.tsv")
    rows = [line.split("\t") for line in table.read_text().splitlines()]
    assert rows[0] == ["phrog_id", "category", "annotations"]
    assert rows[1] == ["1", "head and packaging", "terminase large subunit"]
    assert rows[2] == ["2", "unknown function", ""]


def test_phrog_table_without_named_columns_keeps_positional_layout(tmp_path):
    phrog = _load("workflow/scripts/extensions/phrog_metadata.py", "phrog_metadata_audit2")
    source = tmp_path / "custom.tsv"
    source.write_text("id\tgroup\tnote1\tnote2\nphrog_7\tlysis\tendolysin\t-\n")
    table = tmp_path / "phrog.tsv"
    phrog.normalize(source, table, tmp_path / "manifest.tsv")
    assert table.read_text().splitlines()[1] == "phrog_7\tlysis\tendolysin"
