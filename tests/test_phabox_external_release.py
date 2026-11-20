"""Compare the saved-table module before and after an external release."""

import shlex
import shutil
import subprocess
import sys
from pathlib import Path

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]
PUBLISH = Path("modules/phabox/scripts/publish.py")


def execute(command, cwd=None):
    result = subprocess.run(command, cwd=cwd, capture_output=True, text=True, check=False)
    assert result.returncode == 0, result.stdout + result.stderr
    return result.stdout


def pipeline(repo, *args):
    return execute([sys.executable, str(repo / "scripts/pipeline.py"), *map(str, args)], cwd=repo)


def planned_publication(repo, project, label, *, module=True):
    sibling = project / f"{label}.yaml"
    cfg = {
        "schema_version": 1,
        "project": {"id": "fixture", "root": str(project)},
        "assay": "metagenome",
        "run": {"directory": label},
        "inputs": {"viral_catalog": "catalog.fna"},
        "modules": {"result_summary": {"enabled": True}},
    }
    if module:
        cfg["modules"]["phabox"] = {"enabled": True, "parameters": {"table": "saved.tsv"}}
    sibling.write_text(yaml.safe_dump(cfg))
    output = pipeline(repo, "plan", "--config", sibling, "--cores", 1)
    commands = [
        shlex.split(line.removeprefix("Shell command: "))
        for line in output.splitlines()
        if line.startswith("Shell command: python ")
    ]
    if not module:
        assert all(not args[1].endswith(PUBLISH.as_posix()) for args in commands)
        return None
    [argv] = [args for args in commands if args[1].endswith(PUBLISH.as_posix())]
    assert Path(argv[1]).resolve() == (repo / PUBLISH).resolve()
    assert "viral_annotation_tool" not in output
    execute([sys.executable, "-B", *argv[1 : argv.index(">")]], cwd=project)
    products = project / label / "results/phabox"
    return [(products / name).read_bytes() for name in ("features.tsv", "status.json")]


@pytest.mark.skipif(not shutil.which("snakemake"), reason="Snakemake unavailable")
def test_saved_phabox_external_release(tmp_path):
    project = tmp_path / "project"
    project.mkdir()
    (project / "catalog.fna").write_text(">fixture\nACGT\n")
    (project / "saved.tsv").write_text("Accession\tLineage\tTYPE\nfixture\tfamily:Toy\ttemperate\n")
    original = planned_publication(ROOT, project, "builtin")
    checkout = tmp_path / "checkout"
    shutil.copytree(
        ROOT,
        checkout,
        ignore=shutil.ignore_patterns(".git", ".ruff_cache", ".pytest_cache", ".snakemake", "__pycache__"),
    )
    external = tmp_path / "external"
    external.mkdir()
    external_module = external / "phabox"
    (checkout / "modules/phabox").rename(external_module)
    expected = planned_publication(checkout, project, "removed", module=False)
    assert expected is None

    release = Path(
        pipeline(
            checkout, "release", "--output", tmp_path / "releases", "--module-dir", external_module
        ).strip()
    )
    assert planned_publication(release, project, "external") == original
