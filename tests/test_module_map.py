"""The checked-in module map is generated; it must match the code and point at real files."""

import importlib.util
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("module_map", ROOT / "scripts/module_map.py")
module_map = importlib.util.module_from_spec(spec)
sys.modules["module_map"] = module_map
spec.loader.exec_module(module_map)


def test_checked_in_map_is_current() -> None:
    expected = module_map.render()
    actual = (ROOT / "docs/development/module-map.md").read_text()
    assert actual == expected, "stale module map; run: python scripts/module_map.py"


def test_every_module_has_template_and_section() -> None:
    text = (ROOT / "docs/development/module-map.md").read_text()
    for name, template in module_map.config_templates().items():
        assert (ROOT / template).is_file(), f"{name}: missing {template}"
        assert f"### `{name}`" in text


def test_every_guarded_module_has_rules_in_the_map() -> None:
    modules, _, _ = module_map.analyse()
    guarded = set()
    for path in (ROOT / "workflow/rules").glob("*.smk"):
        guarded |= set(re.findall(r"^if CTX\.enabled\(['\"](\w+)['\"]\)\s*:", path.read_text(), flags=re.M))
    assert guarded
    for name in guarded:
        assert modules[name].rules, f"{name} has a guard but the map found no rules"


def test_referenced_files_exist() -> None:
    modules, shared, _ = module_map.analyse()
    entries = list(modules.values()) + [item[1] for item in shared]
    for entry in entries:
        entry.helpers = module_map.helper_closure(entry.scripts)
        for script in entry.scripts | entry.helpers:
            assert (ROOT / "workflow/scripts" / script).exists(), script
        for env in entry.envs:
            assert (ROOT / "workflow/envs" / f"{env}.yaml").is_file(), env


def test_evidence_table_lists_every_module() -> None:
    text = (ROOT / "docs/development/evidence.md").read_text()
    for name in module_map.MODULES:
        assert f"| `{name}` |" in text, f"{name} missing from docs/development/evidence.md"
