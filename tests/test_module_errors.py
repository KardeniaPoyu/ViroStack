"""Module declarations extend the same error contract without editing the controller."""

import sys
from pathlib import Path

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow/scripts"))
from control import errors  # noqa: E402


def declare(repo, name, *, declarations=None):
    directory = repo / "modules" / name
    directory.mkdir(parents=True)
    manifest = {"name": name}
    if declarations is not None:
        manifest["errors"] = declarations
    (directory / "module.yaml").write_text(yaml.safe_dump(manifest))


def code(code, **fields):
    return {"code": code, "title": "A module error", "next_step": "Check CONFIG or RUN", **fields}


def test_module_declarations_extend_the_core_in_anchor_order(tmp_path, monkeypatch):
    declare(tmp_path, "legacy")
    declare(tmp_path, "first", declarations=[code("MOD002", after="MOD001"), code("MOD003")])
    declare(tmp_path, "second", declarations=[code("MOD001", after="CFG001")])
    registry = errors.load_registry(tmp_path)
    assert list(registry)[:4] == ["CFG001", "MOD001", "MOD002", "CFG002"]
    assert list(registry)[-1] == "MOD003"
    assert registry["LCK001"] == errors.REGISTRY["LCK001"]

    monkeypatch.setattr(errors, "_runtime_registry", lambda: registry)
    assert errors.render_error(errors.ControlError("problem", code="MOD002"), "settings.yml", "trial") == [
        "ERROR [MOD002]: problem",
        "NEXT: Check settings.yml or trial",
        "DOCS: docs/usage/errors.md#mod002",
    ]
    assert 'id="mod002"' in errors.render_markdown(tmp_path)


def test_core_rendering_does_not_read_manifests_before_release_dispatch(monkeypatch):
    def cannot_load():
        raise AssertionError("lock error handling must not consult module manifests")

    monkeypatch.setattr(errors, "_runtime_registry", cannot_load)
    assert errors.render_error(errors.ControlError("invalid lock", code="LCK001"))[0] == (
        "ERROR [LCK001]: invalid lock"
    )


@pytest.mark.parametrize(
    ("declarations", "problem"),
    [
        ({}, "errors must be a list"),
        ([{"title": "missing fields"}], "needs code, title and next_step"),
        ([code("mod001")], "three capital letters"),
        ([code("MOD001", next_step="a\nb")], "one nonempty line"),
        ([code("CFG001")], "error code CFG001 is already declared"),
        ([code("MOD001"), code("MOD001")], "error code MOD001 is already declared"),
        ([code("MOD001", after="NOO001")], "unknown error order anchor NOO001"),
        ([code("MOD001", after="MOD002"), code("MOD002", after="MOD001")], "Cyclic error order anchors"),
    ],
)
def test_module_error_declaration_is_validated(tmp_path, declarations, problem):
    declare(tmp_path, "fixture", declarations=declarations)
    with pytest.raises(ValueError, match=problem):
        errors.load_registry(tmp_path)


def test_duplicate_across_modules_names_both_manifests(tmp_path):
    declare(tmp_path, "first", declarations=[code("MOD001")])
    declare(tmp_path, "second", declarations=[code("MOD001")])
    with pytest.raises(ValueError, match="error code MOD001 is already declared") as err:
        errors.load_registry(tmp_path)
    assert "/modules/first/module.yaml" in str(err.value)
    assert "/modules/second/module.yaml" in str(err.value)
