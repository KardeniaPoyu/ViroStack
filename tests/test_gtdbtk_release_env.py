"""Host trees are built with a GTDB-Tk that reads the configured GTDB release.

GTDB-Tk reads only the reference data releases upstream lists for each version
(ecogenomics.github.io/GTDBTk/installing): r226 needs 2.4.1 to 2.6.1, r232 2.7.0 or later. The tree
rule used the single gtdbtk environment (2.7.2) for every release, so r226 trees for the iPHoP Jun25
database could not be built (route-2 formal run, 2026-11-25).
"""

import importlib.util
import json
import shutil
import sys
from pathlib import Path

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]


def load(name):
    spec = importlib.util.spec_from_file_location(name, ROOT / f"scripts/{name}.py")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


pf = load("plan_fingerprint")


def plan_trees(tmp_path, release):
    if not shutil.which("snakemake"):
        pytest.skip("Snakemake is not installed")
    project = tmp_path / "project"
    parameters = {
        "mode": "custom",
        "build_trees": True,
        "taxonomy": "table.tsv",
        "gtdb_release": release,
        "compatibility_evidence": "table.tsv",
        "bacteria_outgroup": "p__Patescibacteria",
    }
    config = pf.make_project(project, {"host_prediction": {"enabled": True, "parameters": parameters}})
    databases = yaml.safe_load((project / "databases.yaml").read_text())
    databases["iphop"]["manifest"] = str(project / "table.tsv")
    databases["gtdb"]["manifest"] = str(project / "table.tsv")
    (project / "databases.yaml").write_text(yaml.safe_dump(databases))
    completed = pf.dry_run(config, project)
    return completed, pf.requested_environments(project / "inspection.json")


@pytest.mark.parametrize(
    ("release", "environment", "other"),
    [("r226", "gtdbtk_r226", "gtdbtk"), ("r232", "gtdbtk", "gtdbtk_r226")],
)
def test_tree_rule_uses_the_gtdbtk_of_the_release(tmp_path, release, environment, other):
    completed, requested = plan_trees(tmp_path, release)
    assert completed.returncode == 0, completed.stdout + completed.stderr
    assert "rule host_build_trees:" in completed.stdout
    assert environment in requested and other not in requested


def test_release_without_a_gtdbtk_environment_is_refused(tmp_path):
    completed, _ = plan_trees(tmp_path, "r220")
    assert completed.returncode != 0
    assert "has no GTDB-Tk environment" in completed.stdout + completed.stderr


def test_r226_environment_pins_a_gtdbtk_that_reads_r226():
    dependencies = yaml.safe_load((ROOT / "workflow/envs/gtdbtk_r226.yaml").read_text())["dependencies"]
    (pin,) = [d for d in dependencies if str(d).startswith("gtdbtk")]
    version = tuple(int(part) for part in pin.split("=")[-1].split("."))
    assert (2, 4, 1) <= version <= (2, 6, 1)
