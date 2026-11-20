"""Module manifests own the descriptions of producer status records."""

import shutil
import sys
from pathlib import Path

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow/scripts"))
from control.status_schema import DOCS_PATH, module_status_docs, render_markdown  # noqa: E402


def manifest(root, name, section):
    directory = root / "modules" / name
    directory.mkdir(parents=True)
    (directory / "module.yaml").write_text(
        yaml.safe_dump({"name": name, "status_docs": section}), encoding="utf-8"
    )


def test_descriptions_and_examples_follow_the_owning_manifest(tmp_path):
    manifest(
        tmp_path,
        "toy",
        {"words": {"no_bins": "No toy rows."}, "nested_example": ["viewer/set.status.json"]},
    )
    meanings, example = module_status_docs(tmp_path)
    assert meanings == {"no_bins": "toy: No toy rows."}
    assert example == ", for example toy' `viewer/set.status.json`"


@pytest.mark.parametrize(
    "section,message",
    [
        ({"words": ["no_bins"]}, "words must be a mapping"),
        ({"words": {"not_registered": "Unknown"}}, "unknown or duplicate"),
        ({"words": {"no_bins": "bad | table"}}, "invalid description"),
        ({"nested_example": ["../outside.status.json"]}, "relative nested paths"),
    ],
)
def test_malformed_declarations_are_rejected(tmp_path, section, message):
    manifest(tmp_path, "toy", section)
    with pytest.raises(ValueError, match=message):
        module_status_docs(tmp_path)


def test_a_second_owner_cannot_replace_a_description(tmp_path):
    for module in ("first", "second"):
        manifest(tmp_path, module, {"words": {"no_bins": "No toy rows."}})
    with pytest.raises(ValueError, match="second: unknown or duplicate producer status word"):
        module_status_docs(tmp_path)


def test_historical_page_remains_available_without_hiding_missing_current_words(tmp_path):
    previous = tmp_path / DOCS_PATH
    previous.parent.mkdir(parents=True)
    shutil.copyfile(ROOT / DOCS_PATH, previous)
    assert render_markdown(tmp_path).encode() == previous.read_bytes()
    manifest(tmp_path, "toy", {"words": {"no_bins": "No toy rows."}})
    with pytest.raises(ValueError, match="Missing descriptions of producer status words"):
        render_markdown(tmp_path)
