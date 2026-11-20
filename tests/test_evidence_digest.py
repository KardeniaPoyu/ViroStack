"""Evidence rows at L3 or above are bound to what their module executes (scripts/evidence_digest.py).

The fast tests work on the checked-in plan-fingerprint records; the last test dry-runs the bound
scenarios in a copy of the checkout and needs Snakemake on PATH.
"""

import copy
import importlib.util
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]


def load(name):
    spec = importlib.util.spec_from_file_location(name, ROOT / f"scripts/{name}.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


pf = load("plan_fingerprint")
ed = load("evidence_digest")
VERIFIED_SCRIPT = "modules/viral_detection/scripts/merge_candidates.py"  # viral_detection
UNVERIFIED_SCRIPT = "modules/viral_diversity/scripts/compute.py"  # viral_diversity (<=L2)


def record(name):
    return json.loads(pf.file_for(name, pf.BASELINES).read_text())


def evidence_text():
    return (ROOT / "docs/development/evidence.md").read_text()


def replace_cell(text, module, cell):
    lines = []
    for line in text.splitlines():
        if line.startswith(f"| `{module}` |"):
            line = "| " + " | ".join([*ed.cells(line)[:-1], cell]) + " |"
        lines.append(line)
    return "\n".join(lines) + "\n"


# ------------------------------------------------------------------ the digest


def test_digest_changes_with_the_module_code_only():
    original = record("combo/core_viral")
    changed = copy.deepcopy(original)
    changed["code"][VERIFIED_SCRIPT] = "0" * 64
    assert pf.module_digest(changed, "viral_detection") != pf.module_digest(original, "viral_detection")
    for other in ("qc", "assembly", "viral_quality", "viral_abundance"):
        assert pf.module_digest(changed, other) == pf.module_digest(original, other), other


def test_digest_covers_imported_helpers_and_environment_pins():
    original = record("combo/core_viral")
    helper = copy.deepcopy(original)
    helper["code"]["workflow/scripts/catalogs/common.py"] = "0" * 64
    assert pf.module_digest(helper, "viral_detection") != pf.module_digest(original, "viral_detection")
    dvf = record("verified/viral_detection_dvf")
    dvf_pin = next(path for path in dvf["environments"] if Path(path).name == "dvf.linux-64.pin.txt")
    pin = copy.deepcopy(dvf)
    pin["environments"][dvf_pin] = "0" * 64
    assert pf.module_digest(pin, "viral_detection") != pf.module_digest(dvf, "viral_detection")
    # core_viral runs VirSorter2, not DeepVirFinder: its viral_detection jobs do not use dvf.
    unused = copy.deepcopy(original)
    unused["environments"][dvf_pin] = "0" * 64
    assert pf.module_digest(unused, "viral_detection") == pf.module_digest(original, "viral_detection")
    pin = copy.deepcopy(original)
    pin["environments"]["workflow/envs/virsorter2.linux-64.pin.txt"] = "0" * 64
    assert pf.module_digest(pin, "viral_detection") != pf.module_digest(original, "viral_detection")
    assert pf.module_digest(pin, "assembly") == pf.module_digest(original, "assembly")


def test_digest_changes_with_a_command_parameter():
    original = record("verified/viral_detection_dvf")
    changed = copy.deepcopy(original)
    for job in changed["jobs"]:
        if job["rule"] == "merge_viral_candidates":
            job["command"] = job["command"].replace("--min-score 0.7", "--min-score 0.8")
    assert pf.module_digest(changed, "viral_detection") != pf.module_digest(original, "viral_detection")


def test_digest_ignores_where_a_file_lives():
    """A moved script with the same content (and no local imports) keeps the digest."""
    original = record("verified/viral_detection_dvf")
    old = next(path for path in original["code"] if Path(path).name == "prepare_dvf.py")
    new = "workflow/scripts/vendor/prepare_dvf_moved.py"
    assert not pf.module_map.repo_helper_closure({old})
    moved = json.loads(json.dumps(original).replace(old, new))
    assert moved != original
    assert pf.module_digest(moved, "viral_detection") == pf.module_digest(original, "viral_detection")


def test_a_module_without_jobs_in_the_scenario_is_refused():
    with pytest.raises(ValueError, match="no jobs"):
        pf.module_content(record("alone/qc"), "viral_detection")


# ------------------------------------------------------------------ the table


def test_every_verified_row_is_bound_or_says_why_not():
    rows = ed.table_rows()
    for module, row in rows.items():
        parsed = ed.parse_cell(module, row["level"], row["cell"])
        if ed.VERIFIED_LEVEL.match(row["level"]):
            assert parsed["kind"] in {"bound", "not_bound", "not_yet_bound"}, module
        else:
            assert parsed["kind"] == "empty", f"{module} is below L3 but has an execution-content cell"


def test_table_digests_equal_the_baseline_records():
    """The checked-in baseline equals the code (plan_fingerprint.py check), so this binds table and code."""
    differences, messages = ed.check(baseline=True)
    assert differences == 0, "\n".join(messages)


def test_module_levels_still_reads_the_level_column():
    module_levels = load("module_levels")
    levels = module_levels.evidence_levels()
    rows = ed.table_rows()
    assert {module: row["level"] for module, row in rows.items()} == levels


def test_an_empty_cell_on_a_verified_row_is_refused():
    text = replace_cell(evidence_text(), "viral_detection", "")
    with pytest.raises(ValueError, match="viral_detection"):
        ed.bound_rows(text)


def test_unbound_verified_rows_are_listed_as_exceptions():
    text = replace_cell(evidence_text(), "viral_detection", "Not yet bound: needs the run's configuration")
    differences, messages = ed.check(baseline=True, text=text)
    assert differences == 0
    assert any(
        "`viral_detection`" in line and "Not yet bound: needs the run's configuration" in line
        for line in messages
    )
    assert not any("`viral_detection`" in line for line in ed.exceptions())
    with pytest.raises(ValueError, match="neither"):
        ed.bound_rows(replace_cell(evidence_text(), "viral_detection", "Not yet bound:"))


def test_a_malformed_cell_is_refused():
    text = replace_cell(evidence_text(), "viral_detection", "`verified/e2e_86599` `abc`")
    with pytest.raises(ValueError, match="neither"):
        ed.bound_rows(text)


def unmarked(row):
    """The row as it was before being marked as changed (the checked-in row may already be marked)."""
    return {**row, "text": row["text"].replace(f"; {ed.CHANGED}", "")}


def test_a_wrong_digest_fails_with_the_row_and_how_to_mark_it():
    rows = ed.bound_rows()
    row = unmarked(rows["viral_detection"])
    stale = "f" * pf.DIGEST_LENGTH
    text = replace_cell(evidence_text(), "viral_detection", f"`{row['scenario']}` `{stale}` {row['text']}")
    differences, messages = ed.check(baseline=True, text=text)
    assert differences == 1
    report = "\n".join(messages)
    assert "`viral_detection`" in report and stale in report and row["digest"] in report
    assert f"`{row['scenario']}` `{row['digest']}` {row['text'].rstrip('.; ')}; " in report
    assert "verified at `f01a6ed`" in report and "execution content changed since" in report


def test_a_row_marked_as_changed_still_compares_its_digest():
    row = unmarked(ed.bound_rows()["viral_detection"])
    marked = ed.kept_cell(row, row["digest"])
    assert (
        marked
        == f"`{row['scenario']}` `{row['digest']}` {row['text'].rstrip('.; ')}; execution content changed since"
    )
    text = replace_cell(evidence_text(), "viral_detection", marked)
    assert ed.check(baseline=True, text=text)[0] == 0
    stale = marked.replace(row["digest"], "0" * pf.DIGEST_LENGTH)
    assert ed.check(baseline=True, text=replace_cell(evidence_text(), "viral_detection", stale))[0] == 1


# ------------------------------------------------------------------ in a copy of the checkout


@pytest.mark.skipif(shutil.which("snakemake") is None, reason="needs snakemake on PATH")
def test_a_changed_verified_module_fails_and_an_unverified_one_does_not(tmp_path):
    copy_root = tmp_path / "checkout"
    for part in (
        "workflow",
        "config",
        "scripts",
        "resources",
        "modules",
        "schemas",
        "tests/fingerprints",
        "tests/fixtures",
    ):
        if (ROOT / part).is_dir():
            shutil.copytree(ROOT / part, copy_root / part, ignore=shutil.ignore_patterns("__pycache__"))
    (copy_root / "docs/development").mkdir(parents=True)
    shutil.copy2(ROOT / "docs/development/evidence.md", copy_root / "docs/development/evidence.md")

    def run():
        return subprocess.run(
            [sys.executable, str(copy_root / "scripts/evidence_digest.py"), "check"],
            capture_output=True,
            text=True,
            env=dict(os.environ),
        )

    unverified = copy_root / UNVERIFIED_SCRIPT
    unverified.write_text(unverified.read_text() + "\n# changed\n")
    passed = run()
    assert passed.returncode == 0, passed.stdout + passed.stderr

    verified = copy_root / VERIFIED_SCRIPT
    verified.write_text(verified.read_text() + "\n# changed\n")
    failed = run()
    assert failed.returncode == 1, failed.stdout + failed.stderr
    assert "`viral_detection`" in failed.stdout
    assert f"code file content changed: {VERIFIED_SCRIPT}" in failed.stdout
    assert "execution content changed since" in failed.stdout
    assert failed.stdout.count("execution content in") == 1, failed.stdout
