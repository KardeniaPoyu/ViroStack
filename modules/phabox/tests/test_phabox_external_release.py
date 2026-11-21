"""Compare the saved-table module before and after an external release."""

import shlex
import shutil
import subprocess
import sys
from pathlib import Path

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[3]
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
    if module:
        [argv] = [args for args in commands if args[1].endswith(PUBLISH.as_posix())]
        assert Path(argv[1]).resolve() == (repo / PUBLISH).resolve()
        assert "viral_annotation_tool" not in output
        execute([sys.executable, "-B", *argv[1 : argv.index(">")]], cwd=project)
    else:
        assert all(not args[1].endswith(PUBLISH.as_posix()) for args in commands)
    [projection] = [args for args in commands if args[1].endswith("/project_abundance_set.py")]
    execute([sys.executable, "-B", *projection[1 : projection.index(">")]], cwd=project)
    summary = output.split("rule publish_typed_summary:", 1)[1].split("Shell command: ", 1)[1].splitlines()[0]
    argv = shlex.split(summary)
    execute([sys.executable, "-B", *argv[1 : argv.index(">")]], cwd=project)
    features = project / label / "results/result_summary/features.tsv"
    header = features.read_text().splitlines()[0].split("\t")
    assert any(column.startswith("phabox.") for column in header) is module
    if module:
        products = project / label / "results/phabox"
        return [(products / name).read_bytes() for name in ("features.tsv", "status.json")]


def planned_native(repo, project):
    config_path = project / "native.yaml"
    config = {
        "schema_version": 1,
        "project": {"id": "fixture", "root": str(project)},
        "assay": "metagenome",
        "run": {"directory": "native"},
        "inputs": {"viral_catalog": "catalog.fna"},
        "databases": "databases.yaml",
        "modules": {"phabox": {"enabled": True, "parameters": {"source": "native"}}},
    }
    config_path.write_text(yaml.safe_dump(config))
    output = pipeline(repo, "plan", "--config", config_path, "--cores", 1)
    assert "rule phabox_native:" in output
    assert "viral_annotation_tool" not in output
    scripts = {PUBLISH.name, "native_operation.py"}
    commands = [
        shlex.split(line.removeprefix("Shell command: "))
        for line in output.splitlines()
        if line.startswith("Shell command: python ")
    ]
    selected = [command for command in commands if Path(command[1]).name in scripts]
    assert {Path(command[1]).name for command in selected} == scripts
    return sorted((Path(command[1]).name, command[2:]) for command in selected)


@pytest.mark.skipif(not shutil.which("snakemake"), reason="Snakemake unavailable")
def test_saved_phabox_external_release(tmp_path):
    project = tmp_path / "project"
    project.mkdir()
    (project / "catalog.fna").write_text(">fixture\nACGT\n")
    (project / "saved.tsv").write_text("Accession\tLineage\tTYPE\nfixture\tfamily:Toy\ttemperate\n")
    original = planned_publication(ROOT, project, "builtin")
    db = project / "fixture-db"
    db.mkdir()
    (db / "fixture.faa").write_text(">fixture\nA\n")
    (db / "fixture.csv").write_text("name\nfixture\n")
    (project / "databases.yaml").write_text(
        yaml.safe_dump({"phabox": {"path": str(db), "version": "fixture"}})
    )
    native = planned_native(ROOT, project)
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
    assert planned_native(release, project) == native
