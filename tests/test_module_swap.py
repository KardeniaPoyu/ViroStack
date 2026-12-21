"""Rehearsal of a swap: an external module takes the place of a built-in one, and nothing else changes.

``phabox`` in its default mode and the example module ``fixture_observations`` both copy a saved table
into a ``votu_features@1`` product, so the swap needs no scientific judgement. The external module enters
through the ordinary ``release --module-dir`` route. Every file is synthetic and nothing is executed.
"""

import json
import shutil
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import module_reads as mr  # noqa: E402
import plan_fingerprint as pf  # noqa: E402
from control.module_release import release_with_modules  # noqa: E402

BUILTIN, EXTERNAL = "phabox", "fixture_observations"
OTHERS = (
    "qc",
    "assembly",
    "viral_detection",
    "viral_quality",
    "viral_catalog",
    "viral_abundance",
    "catalog_quality",
    "viral_diversity",
    "gene_sharing",
    "sample_summary",
    "result_summary",
    "report",
)


def selection(name, parameters):
    modules = {module: {"enabled": True} for module in OTHERS}
    for module in OTHERS:
        if module in pf.ALONE_PARAMETERS and module != "viral_diversity":
            modules[module]["parameters"] = pf.ALONE_PARAMETERS[module]
    return {**modules, name: {"enabled": True, "parameters": parameters}}


def planned_jobs(repo, project, modules, monkeypatch):
    """Module (or rule, for a rule of no built-in module) -> its planned jobs, for the code in ``repo``."""
    shutil.rmtree(project, ignore_errors=True)
    config = pf.make_project(project, modules, pf.wiring_without_inputs())
    with monkeypatch.context() as patch:
        patch.setattr(pf, "REPO", repo)
        done = pf.dry_run(config, project)
        assert done.returncode == 0, done.stdout + done.stderr
        jobs = pf.parse_jobs(done.stdout, pf.normaliser(project))
    owners, found = mr.rule_owners(), {}
    for job in jobs:
        if job["rule"] != "all":
            found.setdefault(mr.job_module(job, owners) or job["rule"], []).append(job)
    return found


@pytest.mark.skipif(shutil.which("snakemake") is None, reason="Snakemake controller unavailable")
def test_a_swap_changes_only_the_modules_the_impact_view_names(tmp_path, monkeypatch):
    release = release_with_modules(ROOT, tmp_path / "releases", [ROOT / "examples/modules" / EXTERNAL])
    project = tmp_path / "project"
    before = planned_jobs(ROOT, project, selection(BUILTIN, {"table": "table.tsv"}), monkeypatch)
    after = planned_jobs(release, project, selection(EXTERNAL, {"observations": "table.tsv"}), monkeypatch)

    assert BUILTIN in before and BUILTIN not in after
    assert EXTERNAL in after and EXTERNAL not in before
    affected = set(mr.impact(mr.derive(mr.baseline_records()), [BUILTIN])["affected_by_replacing"])
    changed = {name for name in before.keys() | after.keys() if before.get(name) != after.get(name)}
    assert changed - {BUILTIN, EXTERNAL} <= affected
    assert "result_summary" in changed
    untouched = set(OTHERS) - affected
    assert len(untouched) >= 10
    assert all(before[name] and before[name] == after[name] for name in untouched)

    # The jobs name the same files; the release holds the same bytes for them.
    frozen = json.loads((release / "release.json").read_text())["files"]
    named = {
        path for name in untouched for job in before[name] for path in pf.REPO_PATH.findall(job["command"])
    }
    assert named and all(frozen[path] == pf.sha256(ROOT / path) for path in named)
    assert f"results/{EXTERNAL}/observations.tsv" in json.dumps(after["result_summary"])
