"""`resume --adopt-release`: an unfinished run continues with newer code only when nothing produced changes."""

import json
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow/scripts"))
from control import adopt  # noqa: E402
from control.identity import (  # noqa: E402
    ADOPT_REQUEST,
    IdentityError,
    begin_attempt,
    digest,
    finish_attempt,
)

MODULES = ["qc", "viral_diversity"]
DIVERSITY = "modules/viral_diversity/scripts/compute.py"


def release(tmp_path, name, files):
    path = tmp_path / name
    path.mkdir()
    (path / "release.json").write_text(json.dumps({"files": files}))
    return path


def unfinished_run(tmp_path, old_release, state="failed"):
    run = tmp_path / "run"
    attempt = run / "provenance/attempts/a1"
    attempt.mkdir(parents=True)
    (attempt / "record.json").write_text(json.dumps({"release": str(old_release)}))
    (run / "provenance/latest-attempt.json").write_text(json.dumps({"attempt": "a1", "state": state}))
    (run / "provenance/run.json").write_text(json.dumps({"identity": "i" * 64, "scientific_identity": {}}))
    return run


def plan(tmp_path, changed, state="failed", produced=()):
    base = {DIVERSITY: "a", "workflow/Snakefile": "a", "workflow/envs/fastp.yaml": "a", "docs/x.md": "a"}
    old = release(tmp_path, "old", base)
    new = release(tmp_path, "new", {**base, **{path: "b" for path in changed}})
    run = unfinished_run(tmp_path, old, state)
    for module in produced:
        (run / "results" / module).mkdir(parents=True)
        (run / "results" / module / "status.json").write_text("{}")
    return adopt.adoption_plan(run, new, MODULES, ROOT)


def test_change_in_a_module_without_products_is_adopted(tmp_path):
    result = plan(tmp_path, [DIVERSITY], produced=["qc"])
    assert result["affected_modules"] == ["viral_diversity"] and result["changed_files"] == [DIVERSITY]


@pytest.mark.parametrize(
    ("changed", "kwargs", "code"),
    [
        ([DIVERSITY], {"produced": ["viral_diversity"]}, "ADP004"),
        (["workflow/Snakefile"], {}, "ADP003"),
        (["workflow/envs/fastp.yaml"], {}, "ADP002"),
        (["modules/extra/envs/extra.yaml"], {}, "ADP002"),  # a module directory's environment
        (["modules/extra/rules.smk"], {}, "ADP003"),  # module directories are execution code too
        ([DIVERSITY], {"state": "succeeded"}, "ADP001"),
        (["docs/x.md"], {}, "ADP001"),  # documentation only: nothing to adopt
    ],
)
def test_refusals(tmp_path, changed, kwargs, code):
    with pytest.raises(IdentityError) as caught:
        plan(tmp_path, changed, **kwargs)
    assert caught.value.code == code


def moved_plan(tmp_path, moves, produced=()):
    """Adoption across files that moved (old path -> new path) with the same content."""
    base = {DIVERSITY: "a", "workflow/rules/diversity.smk": "d", "workflow/Snakefile": "a"}
    old = release(tmp_path, "old", base)
    new_files = dict(base)
    for before, after in moves.items():
        new_files[after] = new_files.pop(before)
    new = release(tmp_path, "new", new_files)
    run = unfinished_run(tmp_path, old)
    for module in produced:
        (run / "results" / module).mkdir(parents=True)
        (run / "results" / module / "status.json").write_text("{}")
    return adopt.adoption_plan(run, new, MODULES, ROOT)


def test_files_that_only_moved_are_unchanged_code(tmp_path):
    # Even a module with products adopts a release in which its rule file only moved.
    moves = {"workflow/rules/diversity.smk": "modules/viral_diversity/rules.smk"}
    result = moved_plan(tmp_path, moves, produced=["viral_diversity"])
    assert result["changed_files"] == [] and result["affected_modules"] == []
    assert result["moved_files"] == [
        {"from": "workflow/rules/diversity.smk", "to": "modules/viral_diversity/rules.smk"}
    ]


def identity(code):
    return {"code": code, "assay": "metagenome", "modules": {}, "samples": {}, "databases": {}}


def test_adoption_moves_the_identity_and_keeps_history(tmp_path):
    run = tmp_path / "run"
    first = begin_attempt(run, identity("old"), {}, tmp_path / "rel-old")
    finish_attempt(run, first, "failed")
    record = json.loads((run / "provenance/run.json").read_text())
    request = {"base_identity": record["identity"], "to_release": "rel-new", "changed_files": [DIVERSITY]}
    (run / ADOPT_REQUEST).write_text(json.dumps(request))
    with pytest.raises(IdentityError) as caught:  # more than the code differs
        adopt.accept_adoption(run, record, {**identity("new"), "assay": "virome"})
    assert caught.value.code == "ADP005"
    second = begin_attempt(run, identity("new"), {}, tmp_path / "rel-new", accept_change=adopt.accept_any)
    after = json.loads((run / "provenance/run.json").read_text())
    assert after["identity"] == digest(identity("new"))
    assert after["identity_history"][-1]["adopted_release"] == "rel-new"
    assert adopt.is_adoption(run, second) and not (run / ADOPT_REQUEST).exists()


def test_without_a_request_a_changed_identity_is_still_refused(tmp_path):
    run = tmp_path / "run"
    finish_attempt(run, begin_attempt(run, identity("old"), {}, tmp_path / "r"), "failed")
    with pytest.raises(IdentityError) as caught:
        begin_attempt(run, identity("new"), {}, tmp_path / "r2", accept_change=adopt.accept_any)
    assert caught.value.code == "IDN002"
