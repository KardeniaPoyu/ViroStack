"""The normal CLI packages local modules and dispatches a project's frozen copy."""

import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]


def cli(repo, *args):
    return subprocess.run(
        [sys.executable, str(repo / "scripts/pipeline.py"), *map(str, args)],
        env={**os.environ, "PYTHONDONTWRITEBYTECODE": "1"},
        capture_output=True,
        text=True,
    )


def external_module(path, name="contig_stats"):
    module = path / name
    shutil.copytree(ROOT / "examples/modules" / name, module, ignore=shutil.ignore_patterns("__pycache__"))
    return module


def assert_ok(result):
    assert result.returncode == 0, result.stdout + result.stderr


def freeze(output, *modules):
    options = [item for module in modules for item in ("--module-dir", module)]
    result = cli(ROOT, "release", "--output", output, *options)
    assert_ok(result)
    return Path(result.stdout.strip())


def test_repeatable_module_package_initializes_default_templates_and_pins_project(tmp_path):
    sources = tmp_path / "study-module-source"
    stats = external_module(sources)
    gc = external_module(sources, "contig_gc")
    release = freeze(tmp_path / "releases", stats, gc)
    assert freeze(tmp_path / "releases", gc, stats) == release
    assert not (ROOT / "modules/contig_stats").exists()

    frozen_script = release / "modules/contig_stats/scripts/lengths.py"
    original = (stats / "scripts/lengths.py").read_bytes()
    (stats / "scripts/lengths.py").write_bytes(original + b"\n# local source edited later\n")
    assert frozen_script.read_bytes() == original
    project = tmp_path / "project"
    result = cli(release, "init", "--project", project)
    assert_ok(result)
    assert f"release {release.name[:12]}" in result.stderr
    config = yaml.safe_load((project / "configs/default/config.yaml").read_text())
    for module in (stats, gc):
        entry = config["modules"][module.name]
        assert entry == {"enabled": False, "config": f"modules/{module.name}.yaml"}
        config_copy = project / "configs/default" / entry["config"]
        assert config_copy.read_bytes() == (module / "config.yaml").read_bytes()
    record = json.loads((project / "virostack.lock").read_text())
    assert record["release_id"] == release.name and record["git_commit"] is None
    assert (project / ".workflow/releases" / release.name / "release.json").read_bytes() == (
        release / "release.json"
    ).read_bytes()


@pytest.mark.skipif(shutil.which("snakemake") is None, reason="Snakemake controller unavailable")
def test_checkout_plans_using_its_project_owned_frozen_module(tmp_path):
    module = external_module(tmp_path / "local")
    project = tmp_path / "study-project"
    release = freeze(project / ".workflow/releases", module)
    assert_ok(cli(release, "init", "--project", project))
    config = project / "configs/default/config.yaml"
    contents = yaml.safe_load(config.read_text())
    contents["modules"]["contig_stats"]["enabled"] = True
    config.write_text(yaml.safe_dump(contents))
    (project / "samples.tsv").write_text("sample\tcontigs\nS1\tassembly.fna\n")
    (project / "assembly.fna").write_text(">contig\nACGT\n")
    assert_ok(cli(ROOT, "check", "--config", config))
    result = cli(ROOT, "plan", "--config", config)
    assert_ok(result)
    assert str(release) in result.stderr
    assert "rule contig_stats:" in result.stdout
    assert "results/contig_stats/S1/lengths.tsv" in result.stdout


def test_declared_sample_product_cannot_silently_emit_no_targets(tmp_path):
    module = external_module(tmp_path / "local")
    release = freeze(tmp_path / "release", module)
    project = tmp_path / "study"
    assert_ok(cli(release, "init", "--project", project))
    config = project / "configs/default/config.yaml"
    contents = yaml.safe_load(config.read_text())
    for name in ("contig_stats", "report"):
        contents["modules"][name]["enabled"] = True
    config.write_text(yaml.safe_dump(contents))
    result = cli(ROOT, "check", "--config", config)
    assert result.returncode == 2 and "ERROR [CFG012]" in result.stderr
    assert "contig_stats" in result.stderr


@pytest.mark.parametrize("problem", ["manifest", "product", "collision", "symlink", "raw-data"])
def test_bad_local_module_never_creates_a_release(tmp_path, problem):
    module = external_module(tmp_path / "local")
    also = []
    if problem == "manifest":
        (module / "module.yaml").write_text("- contig_stats\n")
    elif problem == "product":
        manifest = module / "module.yaml"
        declaration = yaml.safe_load(manifest.read_text())
        declaration["provides"] = {"feature_set": {"type": "votu_features@999"}}
        manifest.write_text(yaml.safe_dump(declaration))
    elif problem == "collision":
        also = [external_module(tmp_path / "other")]
    elif problem == "symlink":
        (module / "other_script.py").symlink_to(ROOT / "scripts/pipeline.py")
    elif problem == "raw-data":
        (module / "reads.fastq").touch()
    output = tmp_path / "releases"
    args = [item for directory in (module, *also) for item in ("--module-dir", directory)]
    result = cli(ROOT, "release", "--output", output, *args)
    assert result.returncode == 2 and not output.exists(), result.stdout + result.stderr
    expected = "CFG017" if problem in {"manifest", "product", "collision"} else "REL001"
    assert f"ERROR [{expected}]" in result.stderr


def test_frozen_init_checks_conflicting_lock_before_writing_config(tmp_path):
    module = external_module(tmp_path / "local")
    release = freeze(tmp_path / "releases", module)
    project = tmp_path / "project"
    project.mkdir()
    lock_path = project / "virostack.lock"
    lock_record = {
        "schema_version": 1,
        "release_id": "0" * 64,
        "git_commit": None,
        "snakemake_version": None,
        "created": "then",
        "upgrades": [],
    }
    lock_path.write_text(json.dumps(lock_record))
    result = cli(release, "init", "--project", project)
    assert result.returncode == 2 and "ERROR [LCK006]" in result.stderr
    assert list(project.iterdir()) == [lock_path]
    assert json.loads(lock_path.read_text()) == lock_record


def test_upgrade_previews_and_pins_exact_package_but_preserves_old_release(tmp_path):
    module = external_module(tmp_path / "local")
    old = freeze(tmp_path / "packages", module)
    project = tmp_path / "project"
    assert_ok(cli(old, "init", "--project", project))
    config = project / "configs/default/config.yaml"
    lock = project / "virostack.lock"
    lock_before = lock.read_bytes()
    script = module / "scripts/lengths.py"
    script.write_text(script.read_text() + "\n# changed source\n")
    new = freeze(tmp_path / "packages", module)
    assert new != old

    diff = cli(ROOT, "upgrade", "--config", config, "--module-release", new)
    assert_ok(diff)
    assert "  contig_stats:" in diff.stdout and "~ modules/contig_stats/scripts/lengths.py" in diff.stdout
    assert lock.read_bytes() == lock_before
    assert not (project / ".workflow/releases" / new.name).exists()

    assert_ok(cli(ROOT, "upgrade", "--config", config, "--module-release", new, "--accept"))
    record = json.loads(lock.read_text())
    assert record["release_id"] == new.name and record["git_commit"] is None
    assert len(record["upgrades"]) == 1
    assert (
        record["upgrades"][0]["from_release"] == old.name and record["upgrades"][0]["to_release"] == new.name
    )
    for package in (old, new):
        local = project / ".workflow/releases" / package.name / "release.json"
        assert local.read_bytes() == (package / "release.json").read_bytes()

    assert_ok(cli(ROOT, "upgrade", "--config", config, "--module-release", new, "--accept"))
    assert json.loads(lock.read_text()) == record


def test_upgrade_refuses_incompatible_or_changed_package_without_replacing_lock(tmp_path):
    module = external_module(tmp_path / "local")
    old = freeze(tmp_path / "packages", module)
    project = tmp_path / "project"
    assert_ok(cli(old, "init", "--project", project))
    config = project / "configs/default/config.yaml"
    lock = project / "virostack.lock"
    lock_before = lock.read_bytes()
    new = freeze(tmp_path / "packages")  # base alone cannot read the added module's configuration
    refused = cli(ROOT, "upgrade", "--config", config, "--module-release", new, "--accept")
    assert refused.returncode == 2 and "The selected package cannot load" in refused.stderr
    assert lock.read_bytes() == lock_before
    assert not (project / ".workflow/releases" / new.name).exists()

    manifest = new / "release.json"
    manifest.chmod(0o644)
    manifest.write_text("[]\n")
    refused = cli(ROOT, "upgrade", "--config", config, "--module-release", new, "--accept")
    assert refused.returncode == 2 and "ERROR [REL004]" in refused.stderr
    assert lock.read_bytes() == lock_before
