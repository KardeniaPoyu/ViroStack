"""Module-owned rendering hooks consume the existing run context."""

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow/scripts"))
from control import methods  # noqa: E402


def test_an_owner_adds_paragraph_and_tool_selection_without_a_core_switch(tmp_path, monkeypatch):
    monkeypatch.setattr(methods, "__file__", str(tmp_path / "workflow/scripts/control/methods.py"))
    owner = tmp_path / "modules" / "observation_report"
    owner.mkdir(parents=True)
    (owner / "methods.py").write_text(
        "def tools(settings, run=None):\n"
        "    return ['fastp'] if settings['included'] else []\n"
        "\n"
        "def paragraph(settings, named, run, source_run=None):\n"
        "    return named('fastp') + ': ' + run.inputs['label'] + ': ' + source_run.name\n",
        encoding="utf-8",
    )
    settings = {"included": True}
    effective = {"inputs": {"label": "recorded"}}
    assert methods.module_tools(owner.name, settings, effective) == ["fastp"]
    assert methods.paragraph(owner.name, settings, {}, effective, tmp_path / "run") == "fastp: recorded: run"


def test_the_candidate_owner_retains_citation_and_tool_choices():
    assert callable(methods._owned_method("viral_detection", "paragraph"))
    references = methods._owned_method("viral_detection", "references")
    assert references({}, None) == []
    assert references({"genomad_candidate_import": "saved.json"}, None) == ["genomad"]
    assert methods.module_tools("viral_detection", {"tools": {"vibrant": True, "virsorter2": False}}) == [
        "vibrant"
    ]
