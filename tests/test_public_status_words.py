"""Producers write the public result states; old run directories with the older words still read.

R28 (decision B, 2026-12-05): every ``status.json`` written by a producer script uses the words of
``lib/states.py`` ``PUBLIC``. The ``LEGACY`` translation stays only for reading run directories made before.
"""

import json
import re
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow/scripts"))
from lib import states  # noqa: E402

# A producer passes the state as the literal second argument of status(...)/write_status(...) or as the
# literal branch of a conditional passed there.
LEGACY_WORDS = ("succeeded", "no_candidates", "all_filtered")
CALL = re.compile(r"\b(?:write_status|status)\(")


def producer_scripts():
    for base in ("modules", "workflow/scripts"):
        for path in sorted((ROOT / base).rglob("*.py")):
            relative = path.relative_to(ROOT).as_posix()
            if "/tests/" in relative or "/vendor/" in relative:
                continue
            yield path


def legacy_state_arguments(text):
    """Lines of a status(...) call whose arguments carry a legacy word, with the call's first lines."""
    found = []
    lines = text.splitlines()
    for number, line in enumerate(lines):
        if not CALL.search(line):
            continue
        window = "\n".join(lines[number : number + 3])
        if any(f'"{word}"' in window for word in LEGACY_WORDS):
            found.append(number + 1)
    return found


def test_producers_write_public_states_only():
    scanned = 0
    offenders = {}
    for path in producer_scripts():
        text = path.read_text(encoding="utf-8")
        if not CALL.search(text):
            continue
        scanned += 1
        found = legacy_state_arguments(text)
        if found:
            offenders[path.relative_to(ROOT).as_posix()] = found
    assert scanned > 15
    # Attempt records (run and MAG attempts) have their own vocabulary and are not result states.
    offenders = {
        k: v
        for k, v in offenders.items()
        if not k.startswith(("workflow/scripts/mag/attempts", "workflow/scripts/control/"))
    }
    # mag_catalog's genome selection writes its own vocabulary ("selected", "no_qualifying_genomes", ...)
    # in the `status` key; "no_candidates" there is not a result state of the public list.
    offenders.pop("modules/mag_catalog/scripts/operations.py", None)
    assert not offenders, offenders


def test_public_words_are_the_only_ones_the_writer_accepts(tmp_path):
    states.write_status(tmp_path / "ok.json", states.EMPTY_CANDIDATES)
    assert json.loads((tmp_path / "ok.json").read_text())["state"] == "empty_candidates"
    for word in LEGACY_WORDS:
        with pytest.raises(ValueError):
            states.write_status(tmp_path / "bad.json", word)


@pytest.mark.parametrize(
    "old, public",
    [
        ("succeeded", "completed"),
        ("no_candidates", "empty_candidates"),
        ("all_filtered", "filtered_all"),
        ("not_run", "disabled"),
        ("provided", "completed"),
    ],
)
def test_run_directories_made_before_still_read(tmp_path, old, public):
    path = tmp_path / "status.json"
    path.write_text(json.dumps({"output_schema_version": 1, "state": old}))
    assert states.read_state(path) == public
