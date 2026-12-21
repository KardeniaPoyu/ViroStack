"""taxonomy_consensus owns the consensus taxonomy and its IMG/VR thresholds (owner decision 2026-12-21).

result_summary keeps no copy of the thresholds: the summary's consensus columns, the IMG/VR feature
projection and the IMG/VR comparison read taxonomy_consensus's settings. When the summary has taxonomy
sources of this run and taxonomy_consensus is off, the run stops (CFG026); sources that are all
imported keep the old calculation for one release.
"""

import runpy
import shutil
from pathlib import Path
from types import SimpleNamespace

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]
HOOKS = ROOT / "modules/result_summary/hooks.py"
needs_snakemake = pytest.mark.skipif(not shutil.which("snakemake"), reason="Snakemake unavailable")


def recipe(tmp_path, **changes):
    api = runpy.run_path(str(ROOT / "scripts/plan_fingerprint.py"))
    config = api["make_project"](tmp_path, api["scenarios"]()["recipe/reads-to-virome-ecology"])
    settings = yaml.safe_load(config.read_text())
    for module, block in changes.items():
        settings["modules"][module] = block
    config.write_text(yaml.safe_dump(settings))
    result = api["dry_run"](config, tmp_path)
    return result, result.stdout + result.stderr


def job(output, rule):
    return output.split(f"rule {rule}:", 1)[1].split("\n\n", 1)[0]


@needs_snakemake
def test_taxonomy_consensus_thresholds_reach_every_imgvr_rule(tmp_path):
    thresholds = {"imgvr_identity_percent": 90.0, "imgvr_query_coverage_percent": 80.0}
    result, output = recipe(tmp_path, taxonomy_consensus={"enabled": True, "parameters": thresholds})
    assert result.returncode == 0, output
    # The summary takes the consensus columns from taxonomy_consensus's product and has no thresholds.
    summary = job(output, "publish_typed_summary")
    assert "taxonomy_consensus/" in summary and "--imgvr-identity" not in summary
    assert "--identity 90.0 --coverage 80.0" in job(output, "summary_imgvr_comparison")
    imgvr_projection = [
        block for block in output.split("rule publish_annotation_features:")[1:] if "--tool imgvr" in block
    ]
    assert len(imgvr_projection) == 1
    assert "--identity 90.0 --coverage 80.0" in imgvr_projection[0].split("\n\n", 1)[0]
    assert "--identity 90.0 --coverage 80.0" in job(output, "taxonomy_consensus")
    assert "95.0" not in output


@needs_snakemake
def test_the_old_result_summary_thresholds_are_rejected_with_their_new_place(tmp_path):
    block = {"enabled": True, "parameters": {"extensions": {"imgvr_identity_percent": 90.0}}}
    result, output = recipe(tmp_path, result_summary=block)
    assert result.returncode != 0
    assert "modules.result_summary.parameters.extensions.imgvr_identity_percent has moved to" in output
    assert "modules.taxonomy_consensus.parameters.imgvr_identity_percent" in output


@needs_snakemake
def test_plan_stops_when_taxonomy_sources_run_and_taxonomy_consensus_is_off(tmp_path):
    result, output = recipe(tmp_path, taxonomy_consensus={"enabled": False})
    assert result.returncode != 0
    assert "CFG026" in output or "enable modules.taxonomy_consensus" in output
    assert "enable modules.taxonomy_consensus" in output


def check(sources, imports, enabled):
    api = runpy.run_path(str(HOOKS))
    ctx = SimpleNamespace(repo=ROOT, enabled=lambda name: name in enabled)
    return api["summary_derivation_owners"](ctx, sources, imports)


def test_only_imported_taxonomy_sources_keep_the_old_calculation():
    sources = {"genomad": "saved/genomad.tsv", "imgvr": "saved/imgvr.tsv"}
    imports = {"genomad": "saved/genomad.tsv", "imgvr": "saved/imgvr.tsv"}
    check(sources, imports, enabled=set())


def test_a_taxonomy_source_of_this_run_needs_taxonomy_consensus():
    from control.config import ConfigError

    sources = {"genomad": "results/viral_detection/genomad.tsv", "imgvr": "saved/imgvr.tsv"}
    imports = {"imgvr": "saved/imgvr.tsv"}
    with pytest.raises(
        ConfigError, match="genomad from this run.*enable modules.taxonomy_consensus"
    ) as error:
        check(sources, imports, enabled=set())
    assert error.value.code == "CFG026"
    check(sources, imports, enabled={"taxonomy_consensus"})
    check({"counts": "results/viral_abundance/counts.tsv"}, {}, enabled=set())
