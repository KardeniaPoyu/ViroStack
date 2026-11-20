"""Producers and `status` share one state vocabulary, and `status` finds nested records
(goal audit-batch4 O1, decision B4-D16 item 10, audit I1 follow-up).

Before: crispr, MetaPhlAn and the MAG steps wrote only their own word under `status`; `status` carried a
second, private table of those words (it missed `no_species_detected`, `no_bins` and `no_proteins`, so such
modules read `unreadable`), and the HTML report showed the raw word. Now each of those producers writes the
public `state` and keeps its word in `status`; one table (`lib.producer_states.PRODUCER_WORDS`) translates the words of
earlier runs. `status` also finds microbial_profiles' `metaphlan/S.status.json` and `humann/S/status.json`.

The records are the ones the producers' own functions write; no tool is run.
"""

import ast
import importlib.util
import json
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow/scripts"))
sys.path.insert(0, str(ROOT / "tests"))
sys.path.insert(0, str(ROOT / "workflow/scripts/mag"))
from control import report, stage_acceptance, status  # noqa: E402
from control.identity import begin_attempt, finish_attempt  # noqa: E402
from control.status import build_report  # noqa: E402
from control import status_schema  # noqa: E402
from control.status_schema import validate  # noqa: E402
from lib import states  # noqa: E402
from test_status import IDENTITY, release  # noqa: E402,F401


class LazyProducerStates:
    """``lib.producer_states``, imported when a test uses it."""

    def __getattr__(self, name):
        return getattr(importlib.import_module("lib.producer_states"), name)


producer_states = LazyProducerStates()


def load(name, relative):
    spec = importlib.util.spec_from_file_location(name, ROOT / relative)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


extensions = load("o1_ext_operations", "workflow/scripts/extensions/operations.py")
mag = load("o1_mag_operations", "modules/mag_catalog/scripts/operations.py")


def producer_words(relative, function):
    """Every string a producer module passes as the word of ``function(path, WORD, ...)``."""
    words = set()
    for node in ast.walk(ast.parse((ROOT / relative).read_text())):
        if isinstance(node, ast.Call) and getattr(node.func, "id", None) == function and len(node.args) > 1:
            choices = [node.args[1]]
            while choices:  # a word, or `a if cond else b` of words
                choice = choices.pop()
                if isinstance(choice, ast.IfExp):
                    choices += [choice.body, choice.orelse]
                elif isinstance(choice, ast.Constant) and isinstance(choice.value, str):
                    words.add(choice.value)
    return words


def test_every_word_a_producer_writes_has_a_public_state():
    written = set().union(*(producer_words(source, "state") for source in extensions.OWNER_SOURCES))
    written |= producer_words("modules/mag_catalog/scripts/operations.py", "write_status")
    assert {"no_spacers_detected", "no_matches", "no_species_detected", "no_bins", "no_proteins"} <= written
    for word in written:
        assert producer_states.producer_state(word) in states.PUBLIC, word


def test_producers_write_the_public_state_and_keep_their_own_word(tmp_path):
    extensions.state(tmp_path / "a.json", "no_spacers_detected", hits=0)
    extensions.state(tmp_path / "b.json", "no_matches", hits=0)
    extensions.state(tmp_path / "c.json", "no_species_detected", native_returncode=1)
    extensions.state(tmp_path / "d.json", "completed")
    mag.write_status(tmp_path, "selected", genomes=2)
    records = {name: json.loads((tmp_path / f"{name}.json").read_text()) for name in "abcd"}
    assert {name: (r["state"], r["status"]) for name, r in records.items()} == {
        "a": ("no_hits", "no_spacers_detected"),
        "b": ("no_hits", "no_matches"),
        "c": ("no_hits", "no_species_detected"),
        "d": ("completed", "completed"),
    }
    selected = json.loads((tmp_path / "status.json").read_text())
    assert (selected["state"], selected["status"], selected["genomes"]) == ("completed", "selected", 2)
    for record in [*records.values(), selected]:
        assert status.recorded_state(record) == record["state"]
        assert report.declared_state(record) == record["state"]  # the HTML report agrees with `status`


def test_a_producer_cannot_write_a_word_without_a_public_state(tmp_path):
    with pytest.raises(ValueError, match="Unknown result state"):
        extensions.state(tmp_path / "x.json", "something_new")
    assert not (tmp_path / "x.json").exists()


def test_records_of_earlier_runs_with_only_a_word_are_still_read():
    expected = {
        "selected": "completed",
        "no_qualifying_genomes": "filtered_all",
        "no_candidates": "empty_candidates",
        "no_spacers_detected": "no_hits",
        "no_matches": "no_hits",
        "no_species_detected": "no_hits",
        "no_bins": "empty_candidates",
        "no_proteins": "empty_candidates",
    }
    for word, public in expected.items():
        assert status.recorded_state({"status": word}) == public
    assert set(producer_states.PRODUCER_WORDS) <= set(expected)


def test_each_producer_word_is_documented_in_the_status_schema():
    meanings, _ = status_schema.module_status_docs()
    assert set(meanings) == set(producer_states.PRODUCER_WORDS)
    page = (ROOT / "docs/usage/status-schema.md").read_text()
    for word in producer_states.PRODUCER_WORDS:
        assert f"| `{word}` | `{producer_states.producer_state(word)}` |" in page


def nested_run(tmp_path, release):  # noqa: F811
    run = tmp_path / "proj/runs/one"
    config = {"modules": {"microbial_profiles": {"enabled": True, "parameters": {}}}}
    attempt = begin_attempt(run, IDENTITY, config, release)
    base = run / "results/microbial_profiles"
    (base / "metaphlan").mkdir(parents=True)
    (base / "humann/S1").mkdir(parents=True)
    # Where microbial_profiles' rules put them: metaphlan/{sample}.status.json, humann/{sample}/status.json.
    extensions.state(base / "metaphlan/S1.status.json", "completed")
    extensions.state(base / "metaphlan/S2.status.json", "no_species_detected", native_returncode=1)
    extensions.state(base / "humann/S1/status.json", "completed", sample="S1")
    finish_attempt(run, attempt, "succeeded")
    return run


def test_status_finds_microbial_profiles_nested_records(tmp_path, release):  # noqa: F811
    run = nested_run(tmp_path, release)
    report_json = build_report(run)
    assert validate(report_json) == []
    assert report_json["modules"] == {"microbial_profiles": "mixed: completed=2, no_hits=1"}
    found = [str(path.relative_to(run)) for path in status.status_files(run, "microbial_profiles")]
    assert found == [
        "results/microbial_profiles/humann/S1/status.json",
        "results/microbial_profiles/metaphlan/S1.status.json",
        "results/microbial_profiles/metaphlan/S2.status.json",
    ]
    assert stage_acceptance.status_files is status.status_files  # stage acceptance finds the same files


def test_a_module_status_json_wins_over_nested_records(tmp_path, release):  # noqa: F811
    run = nested_run(tmp_path, release)
    states.write_status(run / "results/microbial_profiles/status.json", "completed")
    assert build_report(run)["modules"] == {"microbial_profiles": "completed"}


def test_discovery_uses_the_names_the_html_report_lists(tmp_path):
    for name in (
        "status.json",
        "S1.status.json",
        "tool_status.json",
        "table.json",
        "status.tsv",
        "notes.json",
    ):
        assert status.is_status_name(name) == report.is_status_file(Path(name)), name
