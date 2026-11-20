"""Keep owned declarations and older reuse registries equivalent."""

import sys
from pathlib import Path

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow/scripts"))
from control.config import ConfigError  # noqa: E402
from control.reuse_table import FeaturePair, load_table  # noqa: E402


def yaml_file(path, value):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(yaml.safe_dump(value, sort_keys=False))


def entry(name, dependency=()):
    return {
        "upstream": list(dependency),
        "omitted_consumers": ["reader.extras"],
        "products": [
            {
                "id": "table",
                "path": f"results/{name}/table.tsv",
                "group": "group",
                "binds": [
                    {
                        "kind": "module_param",
                        "module": "reader",
                        "path": ["files", "source"],
                        "when": {"path": ["files", "enabled"], "equals": True},
                        "when_source": {"path": ["policy"], "equals": "default"},
                    }
                ],
            }
        ],
    }


def feature_declaration():
    return {
        "type": "votu_features@1",
        "table": "features.tsv",
        "status": "status.json",
        "fields": {"value": {"type": "number", "unit": "fraction"}},
    }


def fixture(root, *, distributed):
    names = ("alpha", "beta", "reader")
    registry = {"beta": entry("beta"), "alpha": entry("alpha", ("beta",))}
    yaml_file(root / "config/config.yaml", {"modules": dict.fromkeys(names, {"enabled": False})})
    yaml_file(root / "config/stages.yaml", {"stages": {"prepare": list(names)}})
    defaults = {
        "alpha": {"policy": "default"},
        "beta": {"policy": "default"},
        "reader": {"files": {"source": None, "enabled": False}},
    }
    for index, name in enumerate(names, start=1):
        directory = root / "modules" / name
        if distributed:
            declaration = {"name": name, "order": index}
            if name in registry:
                declaration.update(reuse=registry[name], reuse_order=list(registry).index(name) + 1)
            if name == "alpha":
                # An existing native sidecar is separate from the previous raw reuse entry.
                declaration["provides"] = {"retained_features": feature_declaration()}
            yaml_file(directory / "module.yaml", declaration)
            yaml_file(directory / "config.yaml", defaults[name])
        else:
            yaml_file(root / "config/modules" / f"{name}.yaml", defaults[name])
    if not distributed:
        yaml_file(root / "config/reuse.yaml", {"schema_version": 1, "modules": registry})

    addon = root / "modules" / "addon"
    yaml_file(addon / "module.yaml", {"name": "addon", "provides": {"summary": feature_declaration()}})
    (addon / "rules.smk").write_text("# Synthetic manifest fixture.\n")
    return registry


def test_owned_declarations_keep_legacy_resolved_order_and_bindings(tmp_path):
    historical, distributed = tmp_path / "old", tmp_path / "new"
    fixture(historical, distributed=False)
    fixture(distributed, distributed=True)
    old, new = load_table(historical), load_table(distributed)
    assert list(new) == list(old) == ["beta", "alpha", "addon"]
    assert new == old
    assert new["alpha"].features == ()
    assert new["alpha"].upstream == ("beta",)
    assert new["addon"].features == (FeaturePair("summary", "features.tsv", "status.json"),)


def test_an_old_registry_and_owner_cannot_declare_the_same_product(tmp_path):
    registry = fixture(tmp_path, distributed=True)
    yaml_file(tmp_path / "config/reuse.yaml", {"schema_version": 1, "modules": {"alpha": registry["alpha"]}})
    with pytest.raises(ConfigError, match="alpha already declares reuse in config/reuse.yaml") as caught:
        load_table(tmp_path)
    assert caught.value.code == "REU010"


def test_ambiguous_owned_reuse_order_is_rejected(tmp_path):
    fixture(tmp_path, distributed=True)
    manifest = tmp_path / "modules/alpha/module.yaml"
    declaration = yaml.safe_load(manifest.read_text())
    declaration["reuse_order"] = 1
    yaml_file(manifest, declaration)
    with pytest.raises(ConfigError, match="duplicate reuse_order 1") as caught:
        load_table(tmp_path)
    assert caught.value.code == "REU010"
