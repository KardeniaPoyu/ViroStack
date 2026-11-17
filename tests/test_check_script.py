"""scripts/check.py --quick: which test files a set of changed files selects, and when it must not narrow.

The selection is a pure function (changed files, module-map units, test texts); nothing here runs the
suite. One test builds the real units to prove the module map is reused, not parsed from markdown.
"""

from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("check_script", REPO / "scripts/check.py")
check = importlib.util.module_from_spec(spec)
sys.modules["check_script"] = check
spec.loader.exec_module(check)

TESTS = {
    "tests/test_alpha.py": "from summarize import x\n",
    "tests/test_beta.py": "run('beta_tool.py')\n",
    "tests/test_gamma.py": "nothing relevant\n",
    "modules/alpha/tests/test_local.py": "local\n",
}
UNITS = [
    check.Unit(
        "alpha",
        frozenset({"workflow/scripts/summary/summarize.py", "config/modules/alpha.yaml"}),
        frozenset({"tests/test_alpha.py"}),
    ),
    check.Unit("beta", frozenset({"workflow/scripts/beta/beta_tool.py"}), frozenset({"tests/test_beta.py"})),
]


def select(*changed):
    return check.select_tests(list(changed), UNITS, TESTS)


def test_changed_test_file_runs_itself():
    assert select("tests/test_gamma.py").tests == ("tests/test_gamma.py",)
    assert select("modules/alpha/tests/test_local.py").tests == ("modules/alpha/tests/test_local.py",)


def test_deleted_test_file_selects_nothing_and_does_not_fall_back():
    result = select("tests/test_removed.py")
    assert result.fallback is None and result.tests == ()


def test_code_file_runs_the_tests_of_its_module():
    result = select("workflow/scripts/summary/summarize.py")
    assert result.fallback is None
    assert result.tests == ("tests/test_alpha.py",)


def test_module_config_template_maps_to_its_module_not_to_shared_configuration():
    result = select("config/modules/alpha.yaml")
    assert result.fallback is None and "tests/test_alpha.py" in result.tests


def test_file_inside_a_module_directory_maps_to_that_module():
    assert select("modules/alpha/scripts/anything.py").tests == ("tests/test_alpha.py",)


def test_stem_mention_adds_tests_beyond_the_module_map():
    tests = {**TESTS, "tests/test_delta.py": "calls summarize() directly\n"}
    result = check.select_tests(["workflow/scripts/summary/summarize.py"], UNITS, tests)
    assert result.tests == ("tests/test_alpha.py", "tests/test_delta.py")


def test_stem_must_be_a_whole_word():
    assert not check.mentions("summarize", "resummarized")
    assert check.mentions("summarize", "x/summarize.py")


def test_unmapped_file_mentioned_by_a_test_selects_that_test():
    tests = {**TESTS, "tests/test_tool.py": "scripts/some_tool.py\n"}
    result = check.select_tests(["scripts/some_tool.py"], UNITS, tests)
    assert result.fallback is None and result.tests == ("tests/test_tool.py",)


@pytest.mark.parametrize(
    "path",
    [
        "workflow/Snakefile",
        "workflow/rules/common.smk",
        "workflow/scripts/control/status.py",
        "scripts/pipeline.py",
        "config/config.yaml",
        "config/databases.yaml",
        "tests/conftest.py",
    ],
)
def test_shared_code_falls_back_to_the_full_run(path):
    result = select(path, "tests/test_gamma.py")
    assert result.fallback and path in result.fallback
    assert result.tests == ()


def test_unmapped_file_falls_back_and_names_the_file():
    result = select("workflow/scripts/lib/unknown_helper_xyz.py")
    assert result.fallback and "unknown_helper_xyz.py" in result.fallback


def test_documentation_needs_no_tests_but_keeps_the_others():
    assert select("docs/usage/notes_xyz.md").tests == ()
    assert select("docs/usage/notes_xyz.md", "tests/test_beta.py").tests == ("tests/test_beta.py",)


def test_several_changes_are_united_and_sorted():
    result = select("workflow/scripts/beta/beta_tool.py", "workflow/scripts/summary/summarize.py")
    assert result.tests == ("tests/test_alpha.py", "tests/test_beta.py")


def test_default_run_is_the_same_step_sequence_as_before(monkeypatch, capsys):
    ran = []
    monkeypatch.setattr(check, "run", lambda step: ran.append(step) or 0)
    assert check.main([]) == 0
    names = [" ".join(step) for step in ran]
    assert names[: len(check.QUICK)] == [" ".join(step) for step in check.QUICK]
    after = ran[len(check.QUICK) :]
    assert after[0] == [check.PY, "-m", "pytest", "-q"]
    assert after[1:3] == [check.EVIDENCE_DIGEST, check.FINGERPRINT]
    assert [step[1] for step in after[3:]] == [
        "examples/create_demo.py",
        ".test/check_demo.py",
        "scripts/pipeline.py",
        "scripts/pipeline.py",
    ]
    assert capsys.readouterr().out == "All checks passed.\n"


def test_jobs_without_xdist_says_so_and_stays_serial(monkeypatch, capsys):
    monkeypatch.setattr(check.importlib.util, "find_spec", lambda name: None)
    assert check.usable_jobs("4") is None
    assert "pytest-xdist is not installed" in capsys.readouterr().out
    assert check.pytest_step(jobs=None) == [check.PY, "-m", "pytest", "-q"]


def test_jobs_with_xdist_adds_the_flag(monkeypatch):
    monkeypatch.setattr(check.importlib.util, "find_spec", lambda name: object())
    assert check.usable_jobs("auto") == "auto"
    assert check.pytest_step(("tests/test_a.py",), "auto")[3:] == ["-q", "-n", "auto", "tests/test_a.py"]


def test_quick_run_reports_selection_and_the_full_check_reminder(monkeypatch, capsys):
    ran = []
    monkeypatch.setattr(check, "run", lambda step: ran.append(step) or 0)
    monkeypatch.setattr(
        check, "quick_selection", lambda base: (check.Selection(("tests/test_alpha.py",), None), 87)
    )
    assert check.main(["--quick"]) == 0
    out = capsys.readouterr().out
    assert "quick: selected tests/test_alpha.py" in out
    assert "quick: 1 of 87 test files; run scripts/check.py without --quick before committing" in out
    assert ran == [*check.QUICK, [check.PY, "-m", "pytest", "-q", "tests/test_alpha.py"]]


def test_quick_fallback_runs_every_step(monkeypatch, capsys):
    ran = []
    monkeypatch.setattr(check, "run", lambda step: ran.append(step) or 0)
    monkeypatch.setattr(
        check, "quick_selection", lambda base: (check.Selection((), "scripts/pipeline.py is shared code"), 87)
    )
    assert check.main(["--quick"]) == 0
    out = capsys.readouterr().out
    assert "running the FULL check instead: scripts/pipeline.py is shared code" in out
    assert [check.PY, "-m", "pytest", "-q"] in ran and check.FINGERPRINT in ran


def test_real_module_map_ties_a_summary_script_to_its_tests():
    tests = check.test_sources()
    units = check.map_units(tests)
    owned = sorted(
        path for unit in units for path in unit.files if path.startswith("workflow/scripts/summary/")
    )
    assert owned, "the module map lists no script under workflow/scripts/summary"
    result = check.select_tests([owned[0]], units, tests)
    assert result.fallback is None
    assert 0 < len(result.tests) < len(tests)
