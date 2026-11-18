"""Owner decision B3-D6 (risk R22): a dRep quality threshold of 0 is refused before a run.

dRep 3.7.1 applies ``-comp``/``-con`` only when they are not 0 (``drep/d_filter.py``:
``if min_comp != False``), so ``mag_catalog.dereplication.max_contamination: 0`` meant "no
contamination filter", not "no contamination". ``check`` now refuses 0 for both settings with code
CFG018, whose NEXT step says that dRep skips 0 and that 100 switches the contamination filter off;
the MAG script refuses it too. No dRep is run here.
"""

import importlib.util
import json
from pathlib import Path
import shutil
import subprocess
import sys

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow/scripts"))
sys.path.insert(0, str(ROOT / "workflow/scripts/mag"))
from control import errors  # noqa: E402
from control.config import ConfigError, load_context  # noqa: E402


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, ROOT / path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


mag = load("mag_operations_b3d6", "workflow/scripts/mag/operations.py")
fixtures = load("dag_fixtures_b3d6", "tests/test_extensions_dag.py")


def catalog_config(tmp_path, dereplication):
    return fixtures.make_config(
        tmp_path,
        "mag_catalog",
        {"genomes": "mags", "quality_table": "quality.tsv", "dereplication": dereplication},
    )


@pytest.mark.parametrize("name", ["min_completeness", "max_contamination"])
def test_control_refuses_a_zero_threshold_with_its_own_code(tmp_path, name):
    ctx = load_context(catalog_config(tmp_path, {name: 0}), ROOT)
    with pytest.raises(ConfigError, match=f"dereplication.{name} is 0: dRep skips") as caught:
        ctx.drep_quality_filters()
    assert caught.value.code == "CFG018"


def test_control_keeps_explicit_values_and_refuses_out_of_range(tmp_path):
    def context(label, dereplication):
        (tmp_path / label).mkdir()
        return load_context(catalog_config(tmp_path / label, dereplication), ROOT)

    ctx = context("both", {"min_completeness": 75, "max_contamination": 100})
    assert ctx.drep_quality_filters() == {"min_completeness": 75, "max_contamination": 100}
    ctx = context("one", {"min_completeness": None, "max_contamination": 5})
    assert ctx.drep_quality_filters() == {"max_contamination": 5}
    for value in (-1, 101, True):
        ctx = context(f"bad{value}", {"max_contamination": value})
        with pytest.raises(ConfigError, match="must be a percentage above 0") as caught:
            ctx.drep_quality_filters()
        assert caught.value.code == "CFG006"


def test_cfg018_next_step_says_drep_skips_zero_and_100_switches_contamination_off():
    info = errors.REGISTRY["CFG018"]
    assert "dRep skips a filter of 0" in info.next_step and "max_contamination: 100" in info.next_step
    assert "## CFG018" in (ROOT / "docs/usage/errors.md").read_text()


@pytest.mark.skipif(shutil.which("snakemake") is None, reason="Snakemake is not installed")
@pytest.mark.parametrize("name", ["min_completeness", "max_contamination"])
def test_check_refuses_a_zero_threshold_before_a_run(tmp_path, name):
    config = catalog_config(tmp_path, {name: 0})
    result = subprocess.run(
        [sys.executable, str(ROOT / "scripts/pipeline.py"), "check", "--config", str(config)],
        capture_output=True,
        text=True,
    )
    assert result.returncode == 2, result.stdout + result.stderr
    assert "ERROR [CFG018]" in result.stderr and f"dereplication.{name} is 0" in result.stderr
    assert "max_contamination: 100" in result.stderr
    assert not (tmp_path / "runs/one/work/mag/effective.json").exists()


@pytest.mark.skipif(shutil.which("snakemake") is None, reason="Snakemake is not installed")
def test_check_accepts_100_to_switch_the_contamination_filter_off(tmp_path):
    config = catalog_config(tmp_path, {"max_contamination": 100})
    result = subprocess.run(
        [sys.executable, str(ROOT / "scripts/pipeline.py"), "check", "--config", str(config)],
        capture_output=True,
        text=True,
    )
    assert result.returncode == 0, result.stdout + result.stderr
    assert json.loads(result.stdout)["modules"] == ["mag_catalog"]


@pytest.mark.parametrize("name", ["min_completeness", "max_contamination"])
def test_mag_script_refuses_zero_before_drep_runs(tmp_path, name):
    parameters = {"completeness": 50, "contamination": 10, "dereplication": {name: 0}}
    with pytest.raises(ValueError, match=f"dereplication.{name} must be a percentage above 0"):
        mag.drep_quality_filters(parameters)
    assert mag.drep_quality_filters({**parameters, "dereplication": {"max_contamination": 100}}) == (50, 100)

    selected = tmp_path / "selected"
    selected.mkdir()
    (selected / "g.fa").write_text(">c\nACGT\n")
    merged = {}
    for module in ("mag_binning", "mag_quality", "mag_catalog", "mag_abundance", "mag_annotation"):
        merged.update(yaml.safe_load((ROOT / "config/modules" / f"{module}.yaml").read_text()))
    merged.update(id_prefix="example", dereplication={name: 0})
    run = mag.Pipeline(
        {
            "parameters": merged,
            "samples": ["a"],
            "assemblies": {},
            "reads": {},
            "selected_genomes": str(selected),
            "genome_info": str(tmp_path / "genomeInfo.csv"),
        },
        tmp_path,
        1,
    )
    calls = []
    run.run = lambda *args, **kwargs: calls.append(args)
    out = tmp_path / "drep"
    out.mkdir()
    with pytest.raises(ValueError, match="dRep skips a filter of 0"):
        run.drep(out)
    assert calls == [] and not (out / "status.json").exists()
