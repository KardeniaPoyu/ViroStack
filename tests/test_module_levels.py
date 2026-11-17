"""README's Verification column is generated from the evidence table and must stay equal to it."""

import importlib.util
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("module_levels", ROOT / "scripts/module_levels.py")
module_levels = importlib.util.module_from_spec(spec)
sys.modules["module_levels"] = module_levels
spec.loader.exec_module(module_levels)


def test_readme_levels_equal_evidence() -> None:
    actual = (ROOT / "README.md").read_text()
    assert actual == module_levels.render(), "stale README levels; run: python scripts/module_levels.py"


def test_every_module_level_appears_in_its_readme_row() -> None:
    levels = module_levels.evidence_levels()
    readme = (ROOT / "README.md").read_text()
    table = readme.split(module_levels.START, 1)[1].split(module_levels.END, 1)[0]
    rows = [module_levels.cells(line) for line in table.strip().splitlines()[2:]]
    for name, level in levels.items():
        row = next(row for row in rows if f"`{name}`" in row[1])
        assert level in row[-1], name


def test_a_promotion_in_evidence_changes_the_readme(tmp_path) -> None:
    levels = dict(module_levels.evidence_levels(), report="L4 (synthetic)")
    rendered = module_levels.render(levels=levels)
    assert rendered != (ROOT / "README.md").read_text()
    assert "<=L2: `sample_summary`, `result_summary`; L4 (synthetic): `report`" in rendered


def test_a_module_missing_from_evidence_is_refused() -> None:
    text = (ROOT / "docs/development/evidence.md").read_text()
    without = "\n".join(line for line in text.splitlines() if not line.startswith("| `report` |"))
    with pytest.raises(ValueError, match="report"):
        module_levels.evidence_levels(without)
