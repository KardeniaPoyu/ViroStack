"""`init --catalog --abundance-dir` adds the matrices to the recipe's own imports (audit V36, goal
audit-batch5 A5).

Audit case: an external recipe binds a DRAM-v table (and CheckV) under `result_summary.imports`. With
`init --catalog` alone the summary read that DRAM-v table (K00001); with `--abundance-dir` too, `init`
replaced the whole mapping with the four matrices, so DRAM-v and CheckV were gone (`dramv_state=not_run`,
no KO) while `init` and the summary still completed. Now the recipe's imports stay and only the
abundance keys are added; a key both name takes what `init` was given, as before.
"""

import shutil
import subprocess
import sys
from pathlib import Path

import pytest
import yaml

from test_summary_bundle_routing import planned_retained_binding

ROOT = Path(__file__).resolve().parents[1]
PIPELINE = ROOT / "scripts/pipeline.py"
MATRICES = {
    "counts": "votu_counts_breadth_filtered.tsv",
    "tpm": "votu_tpm.tsv",
    "rpkm": "votu_rpkm.tsv",
    "mean_depth": "votu_mean_depth.tsv",
}


def products(folder: Path) -> Path:
    folder.mkdir(parents=True)
    (folder / "votus.fna").write_text(">v1\nACGTACGTAC\n")
    for filename in MATRICES.values():
        (folder / filename).write_text("vOTU\tS1\nv1\t2\n")
    (folder / "dramv.tsv").write_text("scaffold\tgene_position\tko_id\nv1\t1\tK00001\n")
    (folder / "quality_summary.tsv").write_text("contig_id\tcheckv_quality\nv1\tHigh-quality\n")
    (folder / "recipe_tpm.tsv").write_text("vOTU\tS1\nv1\t9\n")
    return folder


def recipe(tmp_path: Path, imports: dict) -> Path:
    """The shipped catalog recipe, renamed, with result_summary imports of its own (an external recipe)."""
    data = yaml.safe_load((ROOT / "config/recipes/catalog-to-virome-ecology.yaml").read_text())
    data["name"] = "lab-recipe"
    for entry in data["modules"]:
        if entry["name"] == "result_summary":
            entry.setdefault("parameters", {})["imports"] = imports
    path = tmp_path / "lab-recipe.yaml"
    path.write_text(yaml.safe_dump(data, sort_keys=False))
    return path


def init(project: Path, recipe_file: Path, folder: Path) -> dict:
    command = [sys.executable, str(PIPELINE), "init", "--project", str(project), "--recipe", str(recipe_file)]
    command += ["--catalog", str(folder / "votus.fna"), "--abundance-dir", str(folder)]
    result = subprocess.run(command, capture_output=True, text=True)
    assert result.returncode == 0, result.stdout + result.stderr
    config = yaml.safe_load((project / "configs/lab-recipe/config.yaml").read_text())
    return config["modules"]["result_summary"]["parameters"]["imports"]


def test_the_recipes_other_imports_stay(tmp_path):
    folder = products(tmp_path / "old")
    own = {"dramv": str(folder / "dramv.tsv"), "checkv": str(folder / "quality_summary.tsv")}
    imports = init(tmp_path / "study", recipe(tmp_path, own), folder)
    assert imports["dramv"] == own["dramv"] and imports["checkv"] == own["checkv"]
    assert {name: imports[name] for name in MATRICES} == {
        name: str(folder / filename) for name, filename in MATRICES.items()
    }


def test_a_key_both_name_takes_what_init_was_given(tmp_path):
    folder = products(tmp_path / "old")
    own = {"dramv": str(folder / "dramv.tsv"), "tpm": str(folder / "recipe_tpm.tsv")}
    imports = init(tmp_path / "study", recipe(tmp_path, own), folder)
    assert imports["tpm"] == str(folder / "votu_tpm.tsv") and imports["dramv"] == own["dramv"]


@pytest.mark.skipif(shutil.which("snakemake") is None, reason="Snakemake is not installed")
def test_the_plan_reads_the_kept_imports(tmp_path):
    folder = products(tmp_path / "old")
    own = {"dramv": str(folder / "dramv.tsv"), "checkv": str(folder / "quality_summary.tsv")}
    project = tmp_path / "study"
    init(project, recipe(tmp_path, own), folder)
    config = project / "configs/lab-recipe/config.yaml"
    databases = yaml.safe_load((config.parent / "databases.yaml").read_text())
    (project / "db/v232").mkdir(parents=True)
    (project / "db/v232/RefSeq.232.g2g.parquet").write_text("fixture")
    (config.parent / "databases.yaml").write_text(
        yaml.safe_dump({n: {"path": "db", "version": "232" if n == "vcontact3" else "x"} for n in databases})
    )
    plan = subprocess.run(
        [sys.executable, str(PIPELINE), "plan", "--config", str(config)], capture_output=True, text=True
    )
    assert plan.returncode == 0, plan.stdout + plan.stderr
    flags = plan.stdout.split("rule dramv_flag_correction:")[1].split("\n\n")[0]
    assert own["dramv"] in flags
    binding, _ = planned_retained_binding(plan.stdout)
    sources = {name: table["path"] for name, table in binding["tables"].items()}
    for bundle in binding["bundles"].values():
        sources.update(bundle["files"])
    assert sources["checkv"] == own["checkv"] and sources["dramv"].endswith(
        "work/dramv_import/annotations.tsv"
    )
    assert sources["tpm"] == str(folder / "votu_tpm.tsv")
