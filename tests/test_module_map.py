"""The checked-in module map is generated; it must match the code and point at real files."""

import importlib.util
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "workflow/scripts"))
from control.modules import all_rule_files, builtin_names, discover  # noqa: E402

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
    for path in all_rule_files(ROOT):
        guarded |= set(re.findall(r"^if CTX\.enabled\(['\"](\w+)['\"]\)\s*:", path.read_text(), flags=re.M))
    assert guarded
    for name in guarded:
        assert modules[name].rules, f"{name} has a guard but the map found no rules"


def test_referenced_files_exist() -> None:
    from control.modules import environment_path

    modules, shared, _ = module_map.analyse()
    entries = list(modules.values()) + [item[1] for item in shared]
    for entry in entries:
        entry.helpers = module_map.helper_closure(entry.scripts)
        for script in entry.scripts | entry.helpers:
            assert (
                ROOT / script if script.startswith("modules/") else ROOT / "workflow/scripts" / script
            ).exists(), script
        for env in entry.envs:
            assert environment_path(ROOT, env).is_file(), env


def test_each_module_has_evidence_in_its_registered_location() -> None:
    text = (ROOT / "docs/development/evidence.md").read_text()
    builtins = builtin_names(ROOT)
    for name in builtins:
        assert f"| `{name}` |" in text, f"{name} missing from docs/development/evidence.md"
    discovered = discover(ROOT, builtins)
    assert set(module_map.MODULES) == {*builtins, *(module["name"] for module in discovered)}
    for module in discovered:
        name, evidence = module["name"], module["evidence"]
        assert f"| `{name}` |" not in text, f"{name} duplicates its own manifest"
        assert all(evidence[key] for key in ("level", "record", "next_gate")), name


def test_mapping_subscripts_resolve_to_every_value() -> None:
    # CTX.env(_call_envs[wc.tool]) names an environment through a literal dict: every value counts.
    modules, _, _ = module_map.analyse()
    assert {"vibrant", "virsorter2", "dvf"} <= modules["viral_detection"].envs
    assert {"genomad", "phabox", "catalog", "eggnog", "dramv"} <= modules["viral_annotation"].envs
    for name in ("viral_detection", "viral_annotation"):
        assert not [item for item in modules[name].unresolved if item.startswith("CTX.env(")], name


def test_databases_chosen_by_tool_selection_resolve_to_registry_names() -> None:
    modules, _, _ = module_map.analyse()
    assert {"dvf_models", "vibrant", "virsorter2"} <= modules["viral_detection"].dbs
    assert "deepvirfinder" not in modules["viral_detection"].dbs  # not a registry resource
    assert {"genomad", "phabox", "imgvr", "eggnog", "dramv"} <= modules["viral_annotation"].dbs
    # User-named database IDs cannot be read from the code and stay unresolved.
    assert "CTX.db(name)" in modules["functional_annotation"].unresolved


def test_checkv_script_family_resolves_to_its_directory() -> None:
    modules, _, _ = module_map.analyse()
    assert {"vendor/checkv/anicalc.py", "vendor/checkv/aniclust.py"} <= modules["viral_catalog"].scripts
    assert not [item for item in modules["viral_catalog"].unresolved if item.startswith("CTX.script(")]


def test_rule_environments_follow_the_conda_directive() -> None:
    envs = module_map.rule_environments()
    assert envs["qc_reads"] == {"names": ["fastp"], "mappings": []}
    caller = envs["viral_caller"]
    assert caller["names"] == []
    assert caller["mappings"] == [
        {
            "values": {"vibrant": "vibrant", "virsorter2": "virsorter2", "deepvirfinder": "dvf"},
            "wildcard": "tool",
        }
    ]
    assert envs["viral_annotation_tool"]["mappings"][0]["values"]["phabox"] == "phabox"
    assert not envs["viral_annotation_tool"].get("unresolved")
    assert "all" not in envs  # no conda directive


def test_a_shared_block_whose_guard_names_a_module_is_its_code_in_any_file(tmp_path) -> None:
    # The MAG setup stays in a shared file when the MAG modules move out; reuse must still compare it.
    (tmp_path / "workflow/rules").mkdir(parents=True)
    (tmp_path / "workflow/rules/shared.smk").write_text(
        'MODS = ("mag_catalog", "mag_quality")\nif any(CTX.enabled(m) for m in MODS):\n    SETUP = 1\n'
    )
    (tmp_path / "modules/mag_catalog").mkdir(parents=True)
    (tmp_path / "modules/mag_catalog/rules.smk").write_text('if CTX.enabled("mag_catalog"):\n    OWN = 2\n')
    own, beside, _ = module_map.rule_code(tmp_path, "mag_catalog")
    assert own == ['if CTX.enabled("mag_catalog"):\n    OWN = 2']
    assert "if any(CTX.enabled(m) for m in MODS):\n    SETUP = 1" in beside
    assert 'MODS = ("mag_catalog", "mag_quality")' in beside
    assert module_map.rule_code(tmp_path, "report")[1] == set()


def test_local_reader_path_enters_code_inventory(tmp_path, monkeypatch):
    import module_map

    base = tmp_path.resolve()
    scripts = base / "workflow/scripts"
    modules = base / "modules"
    destination = modules / "example/scripts/native.py"
    destination.parent.mkdir(parents=True)
    destination.write_text("count = 1\n")
    scripts.mkdir(parents=True)
    path = scripts / "consumer.py"
    path.write_text('reader = "modules/example/scripts/native.py"\n')
    monkeypatch.setattr(module_map, "REPO", base)
    monkeypatch.setattr(module_map, "MODULE_DIRS", modules)
    monkeypatch.setattr(module_map, "SCRIPTS", scripts)
    assert module_map.import_targets(path) == {destination}


def test_owned_scripts_enter_code_inventory_without_literal_rule_paths(tmp_path, monkeypatch):
    module = tmp_path / "modules/example"
    owned = {"modules/example/hooks.py", "modules/example/scripts/report.py"}
    for relative in (*owned, "modules/example/tests/test_report.py"):
        path = tmp_path / relative
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text("")
    monkeypatch.setattr(module_map, "REPO", tmp_path)
    monkeypatch.setattr(module_map, "MODULE_DIRS", module.parent)
    monkeypatch.setattr(module_map, "MODULES", ("example",))
    monkeypatch.setattr(module_map, "rule_files", lambda: [])

    modules, _, _ = module_map.analyse()

    assert modules["example"].owned == owned
    assert not modules["example"].local
