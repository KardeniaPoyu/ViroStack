"""Database last mile: register/build/tool-setup --write-config, tool-setup commands, check guidance."""

import importlib.util
import json
import shutil
import stat
import subprocess
import sys
import tarfile
from pathlib import Path

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]
PIPELINE = ROOT / "scripts/pipeline.py"
RECIPE = "reads-to-votu-abundance"
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "workflow/scripts"))
from control import dbguide  # noqa: E402
from control.modules import environment_path  # noqa: E402
from databases import config_entry, tool_setup  # noqa: E402

MANAGER = ROOT / "workflow/scripts/databases/manage.py"
spec = importlib.util.spec_from_file_location("database_manager", MANAGER)
manager = importlib.util.module_from_spec(spec)
spec.loader.exec_module(manager)

RECIPE_DATABASES = """# header comment
# Needed by virsorter2. keep this comment
virsorter2:
  path: ''  # fill me
  version: ''
  manifest: ''

# Needed by checkv.
checkv:
  path: ''
  version: ''
  manifest: ''
"""


def values(path="/ref/vs2/data", version="v1", manifest="/ref/vs2/manifest.json"):
    return {"path": path, "version": version, "manifest": manifest}


def databases_file(tmp_path, text=RECIPE_DATABASES):
    target = tmp_path / "databases.yaml"
    target.write_text(text)
    return target


def run_manager(*argv):
    return manager.main([str(item) for item in argv])


# The layout `virsorter setup` (2.2.4) writes; group/<group>/model are the classifiers.
VIRSORTER_FILES = {
    "hmm/viral/combined.hmm": "HMMER3/f\n",
    "hmm/pfam/Pfam-A-Viruses.hmm": "HMMER3/f\n",
    "group/dsDNAphage/model": "pickle\n",
    "group/dsDNAphage/hallmark-gene.list": "gene\n",
    "rbs/rbs-catetory.tsv": "rbs\tcategory\n",
}


def make_virsorter_dir(path):
    for name, text in VIRSORTER_FILES.items():
        (path / name).parent.mkdir(parents=True, exist_ok=True)
        (path / name).write_text(text)
    (path / "Done_all_setup").touch()
    return path


# ---- --write-config -----------------------------------------------------------------------------


def test_new_entry_keeps_comments_and_other_entries(tmp_path):
    target = databases_file(tmp_path)
    result = config_entry.write_config_entry(target, "virsorter2", values())
    text = target.read_text()
    assert result["action"] == "updated" and result["backup"] is None
    assert "# header comment" in text and "# Needed by virsorter2. keep this comment" in text
    assert "# fill me" in text and "# Needed by checkv." in text
    data = yaml.safe_load(text)
    assert data["virsorter2"] == values()
    assert data["checkv"] == {"path": "", "version": "", "manifest": ""}
    assert not list(tmp_path.glob("*.bak*"))


def test_resource_missing_from_file_is_appended(tmp_path):
    target = databases_file(tmp_path, "# only a comment\n{}\n")
    result = config_entry.write_config_entry(target, "checkv", values("/ref/checkv/data"))
    assert result["action"] == "added"
    assert "# only a comment" in target.read_text()
    assert yaml.safe_load(target.read_text())["checkv"]["path"] == "/ref/checkv/data"


def test_missing_file_is_created(tmp_path):
    target = tmp_path / "new" / "databases.yaml"
    config_entry.write_config_entry(target, "checkv", values())
    assert yaml.safe_load(target.read_text())["checkv"] == values()


def test_same_path_updates_version_and_manifest(tmp_path):
    target = databases_file(tmp_path)
    config_entry.write_config_entry(target, "virsorter2", values())
    newer = values(version="v2", manifest="/ref/new.json")
    result = config_entry.write_config_entry(target, "virsorter2", newer)
    data = yaml.safe_load(target.read_text())
    assert result["action"] == "updated"
    assert data["virsorter2"] == values(version="v2", manifest="/ref/new.json")
    assert (
        config_entry.write_config_entry(target, "virsorter2", values(version="v2", manifest="/ref/new.json"))[
            "action"
        ]
        == "unchanged"
    )


def test_other_keys_of_an_entry_are_preserved(tmp_path):
    target = databases_file(tmp_path, "virsorter2:\n  path: /ref/vs2/data\n  note_for_me: keep\n")
    config_entry.write_config_entry(target, "virsorter2", values())
    entry = yaml.safe_load(target.read_text())["virsorter2"]
    assert entry["note_for_me"] == "keep" and entry["manifest"] == "/ref/vs2/manifest.json"


def test_different_path_is_refused_without_replace(tmp_path):
    target = databases_file(tmp_path)
    config_entry.write_config_entry(target, "virsorter2", values())
    before = target.read_text()
    with pytest.raises(config_entry.ConfigWriteError, match="--replace"):
        config_entry.write_config_entry(target, "virsorter2", values(path="/elsewhere/data"))
    assert target.read_text() == before


def test_replace_repoints_and_keeps_a_backup(tmp_path):
    target = databases_file(tmp_path)
    config_entry.write_config_entry(target, "virsorter2", values())
    before = target.read_text()
    moved = values(path="/elsewhere/data")
    result = config_entry.write_config_entry(target, "virsorter2", moved, replace=True)
    assert yaml.safe_load(target.read_text())["virsorter2"]["path"] == "/elsewhere/data"
    assert Path(result["backup"]).read_text() == before


def test_unusual_shape_falls_back_to_rewrite_with_backup(tmp_path):
    original = "# precious\ncheckv: {path: '', version: ''}\nvirsorter2:\n  path: ''\n"
    target = databases_file(tmp_path, original)
    result = config_entry.write_config_entry(target, "checkv", values("/ref/checkv/data"))
    assert result["comments_preserved"] is False
    assert Path(result["backup"]).read_text() == original
    assert yaml.safe_load(target.read_text())["checkv"]["path"] == "/ref/checkv/data"
    assert yaml.safe_load(target.read_text())["virsorter2"] == {"path": ""}


def test_invalid_yaml_is_never_overwritten(tmp_path):
    target = databases_file(tmp_path, "checkv: [unclosed\n")
    with pytest.raises(config_entry.ConfigWriteError, match="not valid YAML"):
        config_entry.write_config_entry(target, "checkv", values())
    assert target.read_text() == "checkv: [unclosed\n"


def test_register_writes_config_and_check_passes_paths(tmp_path, capsys):
    source = make_virsorter_dir(tmp_path / "vs2")
    target = databases_file(tmp_path)
    receipt = tmp_path / "receipts" / "virsorter2.json"
    code = run_manager(
        "register",
        "--resource",
        "virsorter2",
        "--source",
        source,
        "--version",
        "vs2-test",
        "--receipt",
        receipt,
        "--write-config",
        target,
    )
    assert code == 0
    printed = json.loads(capsys.readouterr().out)
    assert printed["config_update"]["action"] == "updated"
    entry = yaml.safe_load(target.read_text())["virsorter2"]
    assert entry == {"path": str(source.resolve()), "version": "vs2-test", "manifest": str(receipt.resolve())}
    saved = json.loads(receipt.read_text())
    assert saved["schema_version"] == 2 and saved["version"] == "vs2-test"


def test_register_refuses_other_path_before_writing_a_receipt(tmp_path):
    first = make_virsorter_dir(tmp_path / "one")
    second = make_virsorter_dir(tmp_path / "two")
    target = databases_file(tmp_path)
    args = ["register", "--resource", "virsorter2", "--version", "vs2-test", "--write-config", target]
    assert run_manager(*args, "--source", first, "--receipt", tmp_path / "r1.json") == 0
    with pytest.raises(SystemExit) as stopped:
        run_manager(*args, "--source", second, "--receipt", tmp_path / "r2.json")
    assert stopped.value.code == 2
    assert not (tmp_path / "r2.json").exists()
    assert run_manager(*args, "--source", second, "--receipt", tmp_path / "r2.json", "--replace") == 0
    assert yaml.safe_load(target.read_text())["virsorter2"]["path"] == str(second.resolve())
    assert list(tmp_path.glob("databases.yaml.bak*"))


def test_version_flag_only_pins_user_supplied_entries(tmp_path):
    with pytest.raises(SystemExit):
        run_manager("plan", "--resource", "checkv", "--root", tmp_path / "ref", "--version", "other")
    with pytest.raises(SystemExit):
        run_manager(
            "register",
            "--resource",
            "virsorter2",
            "--source",
            tmp_path,
            "--version",
            "bad label",
            "--receipt",
            tmp_path / "r.json",
        )


def test_write_config_is_refused_for_validate_and_structure_only(tmp_path):
    source = make_virsorter_dir(tmp_path / "vs2")
    target = databases_file(tmp_path)
    for extra in (["validate"], ["register", "--structure-only", "--receipt", tmp_path / "r.json"]):
        with pytest.raises(SystemExit):
            run_manager(
                *extra,
                "--resource",
                "virsorter2",
                "--version",
                "v",
                "--source",
                source,
                "--write-config",
                target,
            )
    assert target.read_text() == RECIPE_DATABASES


def test_build_writes_config_for_an_automatic_recipe(tmp_path, monkeypatch):
    raw = tmp_path / "raw.tar.gz"
    payload = tmp_path / "payload" / "db"
    payload.mkdir(parents=True)
    (payload / "genes.faa").write_text(">a\nMKW\n")
    with tarfile.open(raw, "w:gz") as tar:
        tar.add(payload.parent, arcname=".")
    registry = tmp_path / "registry.yaml"
    definition = {
        "version": "1.0",
        "access": "automatic",
        "source_url": "https://example.invalid/a.tar.gz",
        "archive": "tar.gz",
        "strip_components": 1,
        "expected": ["genes.faa"],
        "validator": "fasta",
    }
    registry.write_text(yaml.safe_dump({"schema_version": 1, "resources": {"toy": definition}}))
    monkeypatch.setattr(manager, "_fetch", lambda url, path, sha: path.write_bytes(raw.read_bytes()))
    target = databases_file(tmp_path, "{}\n")
    code = run_manager(
        "build",
        "--registry",
        registry,
        "--resource",
        "toy",
        "--root",
        tmp_path / "ref",
        "--write-config",
        target,
    )
    assert code == 0
    entry = yaml.safe_load(target.read_text())["toy"]
    assert entry["version"] == "1.0"
    assert Path(entry["path"]) == (tmp_path / "ref/toy/1.0/data").resolve()
    assert Path(entry["manifest"]).is_file()


# ---- tool-setup ---------------------------------------------------------------------------------


def fake_conda(tmp_path, fail=False, install_deps=False):
    """A stand-in conda that records its calls and fakes `virsorter setup` output.

    Like the real setup it leaves Snakemake's `.snakemake/` and the `conda_envs/` prefix in the
    database folder; that prefix holds an environment unless the call has --skip-deps-install.
    """
    script = tmp_path / "fake-bin" / "conda"
    script.parent.mkdir(exist_ok=True)
    calls = tmp_path / "calls.jsonl"
    body = f"""#!{sys.executable}
import json, sys
from pathlib import Path
argv = sys.argv[1:]
Path({str(calls)!r}).open("a").write(json.dumps(argv) + "\\n")
if argv[:2] == ["env", "create"]:
    (Path(argv[argv.index("-p") + 1]) / "conda-meta").mkdir(parents=True)
elif argv[0] == "run":
    if {fail!r}:
        sys.exit(3)
    target = Path(argv[argv.index("-d") + 1])
    for name, text in {VIRSORTER_FILES!r}.items():
        (target / name).parent.mkdir(parents=True, exist_ok=True)
        (target / name).write_text(text)
    (target / "Done_all_setup").touch()
    (target / ".snakemake" / "log").mkdir(parents=True)
    (target / ".snakemake" / "log" / "setup.snakemake.log").write_text("log\\n")
    (target / "conda_envs").mkdir()
    if {install_deps!r} or "--skip-deps-install" not in argv:
        (target / "conda_envs" / "601b2793" / "bin").mkdir(parents=True)
        (target / "conda_envs" / "601b2793" / "bin" / "python3").symlink_to("python3.8")
"""
    script.write_text(body)
    script.chmod(script.stat().st_mode | stat.S_IEXEC)
    return script, calls


def dry_run(root, *extra):
    return run_manager("tool-setup", "--resource", "virsorter2", "--root", root, "--dry-run", *extra)


def test_plan_command_construction(tmp_path):
    registry = manager.load_registry(ROOT / "resources/databases/registry.yaml")
    setup = tool_setup.tool_setup_for("virsorter2")
    plan = tool_setup.build_plan(ROOT, setup, tmp_path / "ref", "2.2.4-x", 4, "/opt/conda/bin/conda")
    prefix = plan["environment_prefix"]
    assert prefix.startswith(str(tmp_path / "ref" / ".tool-envs" / "virsorter2-"))
    assert plan["create_environment"] == [
        "/opt/conda/bin/conda",
        "env",
        "create",
        "-y",
        "-p",
        prefix,
        "-f",
        str(environment_path(ROOT, setup.environment)),
    ]
    stage = tmp_path / "ref/.staging/virsorter2-2.2.4-x/data"
    assert plan["setup_command"] == [
        "/opt/conda/bin/conda",
        "run",
        "-p",
        prefix,
        "--no-capture-output",
        "virsorter",
        "setup",
        "-d",
        str(stage),
        "--skip-deps-install",
        "-j",
        "4",
    ]
    assert plan["destination"] == str(tmp_path / "ref/virsorter2/2.2.4-x/data")
    assert registry["virsorter2"]["environment"] == setup.environment


def test_micromamba_commands_and_existing_environment(tmp_path):
    setup = tool_setup.tool_setup_for("virsorter2")
    spec_file = tool_setup.env_file(ROOT, setup)
    prefix = tool_setup.env_prefix(tmp_path, setup, spec_file)
    created = tool_setup.create_command("/x/micromamba", prefix, spec_file)
    assert created[:3] == ["/x/micromamba", "create", "-y"]
    assert "--no-capture-output" not in tool_setup.run_command("/x/micromamba", prefix, ["a"])
    (prefix / "conda-meta").mkdir(parents=True)
    assert tool_setup.build_plan(ROOT, setup, tmp_path, "v", 1, "conda")["create_environment"] is None


def test_default_label_uses_the_pinned_tool_version():
    setup = tool_setup.tool_setup_for("virsorter2")
    label = tool_setup.default_label(tool_setup.env_file(ROOT, setup), setup, "20260101")
    assert label == "2.2.4-setup20260101"


def test_dry_run_prints_plan_and_changes_nothing(tmp_path, capsys):
    root = tmp_path / "ref"
    assert dry_run(root, "--conda-exe", "/opt/conda/bin/conda", "--version", "vs2-a", "--threads", "2") == 0
    plan = json.loads(capsys.readouterr().out)
    assert plan["execution"] == "dry_run" and plan["version"] == "vs2-a"
    assert plan["setup_command"][-1] == "2"
    assert not root.exists()


def test_dry_run_works_without_conda(tmp_path, monkeypatch, capsys):
    monkeypatch.setattr(tool_setup.shutil, "which", lambda name: None)
    assert dry_run(tmp_path / "ref") == 0
    assert json.loads(capsys.readouterr().out)["conda"] is None


@pytest.mark.parametrize("resource, message", [("checkv", "no tool-setup route"), ("vibrant", "cannot yet")])
def test_unsupported_resources_are_refused(tmp_path, resource, message, capsys):
    with pytest.raises(SystemExit):
        run_manager("tool-setup", "--resource", resource, "--root", tmp_path / "ref", "--dry-run")
    assert message in capsys.readouterr().err


def test_root_inside_the_checkout_is_refused(capsys):
    with pytest.raises(SystemExit):
        dry_run(ROOT / "refs-must-not-live-here")
    assert "outside the source checkout" in capsys.readouterr().err


def test_unsafe_version_label_is_refused(tmp_path):
    with pytest.raises(SystemExit):
        dry_run(tmp_path / "ref", "--version", "../escape")


def test_existing_version_is_never_rebuilt_in_place(tmp_path, capsys):
    (tmp_path / "ref" / "virsorter2" / "vs2-a").mkdir(parents=True)
    with pytest.raises(SystemExit):
        dry_run(tmp_path / "ref", "--version", "vs2-a")
    assert "never upgraded or rebuilt in place" in capsys.readouterr().err


def test_real_run_needs_conda(tmp_path, monkeypatch, capsys):
    monkeypatch.setattr(tool_setup.shutil, "which", lambda name: None)
    monkeypatch.setattr(manager, "platform_supports_tools", lambda: True)
    with pytest.raises(SystemExit):
        run_manager("tool-setup", "--resource", "virsorter2", "--root", tmp_path / "ref")
    assert "No conda" in capsys.readouterr().err
    assert not (tmp_path / "ref").exists()


def test_real_run_needs_linux_x86_64(tmp_path, monkeypatch, capsys):
    monkeypatch.setattr(manager, "platform_supports_tools", lambda: False)
    conda, calls = fake_conda(tmp_path)
    with pytest.raises(SystemExit):
        run_manager(
            "tool-setup", "--resource", "virsorter2", "--root", tmp_path / "ref", "--conda-exe", conda
        )
    assert "Linux x86_64" in capsys.readouterr().err
    assert not calls.exists()


def test_execution_with_a_fake_conda_publishes_and_registers(tmp_path, monkeypatch, capsys):
    monkeypatch.setattr(manager, "platform_supports_tools", lambda: True)
    conda, calls = fake_conda(tmp_path)
    root = tmp_path / "ref"
    target = databases_file(tmp_path)
    code = run_manager(
        "tool-setup",
        "--resource",
        "virsorter2",
        "--root",
        root,
        "--version",
        "vs2-a",
        "--conda-exe",
        conda,
        "--threads",
        "3",
        "--write-config",
        target,
    )
    assert code == 0
    result = json.loads(capsys.readouterr().out)
    final = root / "virsorter2" / "vs2-a"
    assert result["execution"] == "completed" and result["config_update"]["action"] == "updated"
    assert (final / "data/hmm/viral/combined.hmm").is_file()
    # Only VirSorter2's data is registered: no environment prefix, no Snakemake records.
    assert sorted(p.name for p in (final / "data").iterdir()) == ["Done_all_setup", "group", "hmm", "rbs"]
    assert (root / ".logs/virsorter2-vs2-a.records/.snakemake/log/setup.snakemake.log").is_file()
    manifest = json.loads((final / "manifest.json").read_text())
    assert manifest["setup_records"] == [
        "removed empty conda_envs/",
        f"moved .snakemake to {root.resolve() / '.logs/virsorter2-vs2-a.records/.snakemake'}",
    ]
    assert manifest["schema_version"] == 2 and manifest["identity_scope"] == "complete_directory"
    assert manifest["validation_level"] == "content_verified" and manifest["path"] == str(final / "data")
    assert manifest["preparation"] == "tool_setup" and manifest["version"] == "vs2-a"
    assert not (root / ".staging" / "virsorter2-vs2-a").exists()
    assert not (root / ".locks" / "virsorter2-vs2-a.lock").exists()
    entry = yaml.safe_load(target.read_text())["virsorter2"]
    expected = {"path": str(final / "data"), "version": "vs2-a", "manifest": str(final / "manifest.json")}
    assert entry == expected
    recorded = [json.loads(line) for line in calls.read_text().splitlines()]
    assert recorded[0][:2] == ["env", "create"] and recorded[1][0] == "run" and recorded[1][-1] == "3"
    with pytest.raises(SystemExit):
        run_manager(
            "tool-setup",
            "--resource",
            "virsorter2",
            "--root",
            root,
            "--version",
            "vs2-a",
            "--conda-exe",
            conda,
        )
    assert len(calls.read_text().splitlines()) == 2
    second = run_manager(
        "tool-setup", "--resource", "virsorter2", "--root", root, "--version", "vs2-b", "--conda-exe", conda
    )
    assert second == 0
    assert [json.loads(line)[0] for line in calls.read_text().splitlines()][2:] == ["run"]


def test_tool_setup_refuses_a_different_config_path_before_any_work(tmp_path, monkeypatch):
    monkeypatch.setattr(manager, "platform_supports_tools", lambda: True)
    conda, calls = fake_conda(tmp_path)
    target = databases_file(tmp_path, "virsorter2:\n  path: /somewhere/else\n")
    with pytest.raises(SystemExit):
        run_manager(
            "tool-setup",
            "--resource",
            "virsorter2",
            "--root",
            tmp_path / "ref",
            "--version",
            "vs2-a",
            "--conda-exe",
            conda,
            "--write-config",
            target,
        )
    assert not calls.exists()
    assert not (tmp_path / "ref").exists()


def test_failed_setup_keeps_staging_and_publishes_nothing(tmp_path, monkeypatch, capsys):
    monkeypatch.setattr(manager, "platform_supports_tools", lambda: True)
    conda, _ = fake_conda(tmp_path, fail=True)
    root = tmp_path / "ref"
    with pytest.raises(SystemExit):
        run_manager(
            "tool-setup",
            "--resource",
            "virsorter2",
            "--root",
            root,
            "--version",
            "vs2-a",
            "--conda-exe",
            conda,
        )
    assert "staging" in capsys.readouterr().err
    assert (root / ".staging" / "virsorter2-vs2-a").is_dir()
    assert not (root / "virsorter2" / "vs2-a").exists()
    assert not (root / ".locks" / "virsorter2-vs2-a.lock").exists()
    with pytest.raises(SystemExit):
        run_manager(
            "tool-setup",
            "--resource",
            "virsorter2",
            "--root",
            root,
            "--version",
            "vs2-a",
            "--conda-exe",
            conda,
        )
    assert "earlier attempt" in capsys.readouterr().err


def test_setup_that_installs_its_own_environment_is_not_published(tmp_path, monkeypatch, capsys):
    # Without --skip-deps-install VirSorter2 solves vs2.yaml into <db>/conda_envs (links included).
    monkeypatch.setattr(manager, "platform_supports_tools", lambda: True)
    conda, _ = fake_conda(tmp_path, install_deps=True)
    root = tmp_path / "ref"
    with pytest.raises(SystemExit):
        run_manager(
            "tool-setup",
            "--resource",
            "virsorter2",
            "--root",
            root,
            "--version",
            "vs2-a",
            "--conda-exe",
            conda,
        )
    assert "setup wrote into" in capsys.readouterr().err
    assert (root / ".staging/virsorter2-vs2-a/data/conda_envs/601b2793").is_dir()
    assert not (root / "virsorter2" / "vs2-a").exists()


def test_bundled_virsorter2_patterns_accept_the_official_layout_only(tmp_path):
    spec = manager.effective_spec(
        manager.load_registry(ROOT / "resources/databases/registry.yaml")["virsorter2"], "vs2-test"
    )
    source = make_virsorter_dir(tmp_path / "vs2")
    assert manager.validate_resource(source, spec, "virsorter2", hash_files=False)["resource"] == "virsorter2"
    (source / "group/dsDNAphage/model").unlink()
    with pytest.raises(manager.ResourceError, match="group/\\*/model"):
        manager.validate_resource(source, spec, "virsorter2", hash_files=False)


def test_locked_resource_is_refused(tmp_path, monkeypatch, capsys):
    monkeypatch.setattr(manager, "platform_supports_tools", lambda: True)
    conda, calls = fake_conda(tmp_path)
    root = tmp_path / "ref"
    (root / ".locks" / "virsorter2-vs2-a.lock").mkdir(parents=True)
    with pytest.raises(SystemExit):
        run_manager(
            "tool-setup",
            "--resource",
            "virsorter2",
            "--root",
            root,
            "--version",
            "vs2-a",
            "--conda-exe",
            conda,
        )
    assert "locked" in capsys.readouterr().err
    assert not calls.exists()


def test_plan_reports_the_route():
    registry = manager.load_registry(ROOT / "resources/databases/registry.yaml")
    routes = {name: manager.resource_route(name, item) for name, item in registry.items()}
    assert routes["checkv"] == "automatic" and routes["virsorter2"] == "tool-setup"
    assert routes["dvf_models"] == "manual"


# ---- check guidance -----------------------------------------------------------------------------


def init_recipe(project):
    command = [sys.executable, str(PIPELINE), "init", "--project", str(project), "--recipe", RECIPE]
    assert subprocess.run(command, capture_output=True, text=True).returncode == 0
    header = "sample\tread1\tread2\tcontigs\tviral_candidates\n"
    (project / "samples.tsv").write_text(header + "S1\tr1.fq\tr2.fq\t\t\n")
    for name in ("r1.fq", "r2.fq"):
        (project / name).write_text("@r\nACGT\n+\nIIII\n")
    return project / "configs" / RECIPE


def test_guidance_for_a_fresh_recipe_project(tmp_path):
    config_dir = init_recipe(tmp_path / "study")
    dbfile = config_dir / "databases.yaml"
    items = dbguide.build_guidance(ROOT, dbfile)
    by_name = {item["resource"]: item for item in items}
    assert set(by_name) == {"vibrant", "vibrant_models", "virsorter2", "dvf_models", "checkv"}
    assert by_name["checkv"]["access"] == "automatic"
    assert by_name["virsorter2"]["access"] == "tool-setup"
    assert by_name["dvf_models"]["access"] == "manual"
    checkv = " ".join(by_name["checkv"]["commands"])
    assert "manage.py plan --resource checkv" in checkv and "manage.py fetch" in checkv
    assert f"build --resource checkv --root REF_ROOT --threads 1 --write-config {dbfile}" in checkv
    virsorter = by_name["virsorter2"]["commands"]
    assert virsorter[0].endswith("--dry-run")
    assert virsorter[1].endswith(f"--write-config {dbfile}") and "tool-setup" in virsorter[1]
    assert "--version LABEL" in by_name["vibrant_models"]["commands"][0]
    assert str(config_dir / "receipts" / "dvf_models.json") in by_name["dvf_models"]["commands"][0]
    assert any("USC-RL v1.0" in note and "PLAN.md" in note for note in by_name["dvf_models"]["notes"])
    assert by_name["virsorter2"]["docs"] == "docs/usage/resource-acquisition.md#virsorter2"
    assert by_name["vibrant"]["docs"] == "docs/usage/resource-acquisition.md#vibrant-and-vibrant_models"
    assert all(item["summary"] for item in items)
    text = "\n".join(dbguide.render_guidance(items, ROOT))
    assert "DATABASES: 5 resource(s)" in text and "$ python workflow/scripts/databases/manage.py" in text


def test_guidance_uses_the_configured_path_when_it_is_absent(tmp_path):
    dbfile = databases_file(tmp_path, "kraken2:\n  path: /nowhere/kraken\n  version: v1\n")
    (item,) = dbguide.build_guidance(ROOT, dbfile)
    assert "path does not exist: /nowhere/kraken" in item["reason"]
    assert "--source /nowhere/kraken" in item["commands"][0]


def test_guidance_names_resources_from_an_error_including_unregistered_ids(tmp_path):
    dbfile = databases_file(tmp_path, "{}\n")
    text = "databases.checkv.path is required by a selected tool\ndatabases.vcontact3.path is required"
    items = dbguide.build_guidance(ROOT, dbfile, error_text=text)
    assert [item["resource"] for item in items] == ["checkv", "vcontact3"]
    # vcontact3 has no registry recipe: it is still named, with the guide section that covers it.
    unregistered = items[1]
    assert unregistered["access"] == "manual" and unregistered["commands"] == []
    assert unregistered["docs"] == "docs/usage/resource-acquisition.md#additional-ids-used-by-optional-rules"
    assert dbguide.build_guidance(ROOT, None) == []


needs_snakemake = pytest.mark.skipif(shutil.which("snakemake") is None, reason="Snakemake is not installed")


def run_check(config):
    return subprocess.run(
        [sys.executable, str(PIPELINE), "check", "--config", str(config)], capture_output=True, text=True
    )


@needs_snakemake
def test_check_prints_per_resource_blocks_for_nothing_registered(tmp_path):
    config_dir = init_recipe(tmp_path / "study")
    result = run_check(config_dir / "config.yaml")
    assert result.returncode == 2
    assert "ERROR [RES001]" in result.stderr
    assert "DATABASES: 5 resource(s)" in result.stderr
    assert "tool-setup --resource virsorter2 --root REF_ROOT" in result.stderr
    assert "build --resource checkv" in result.stderr


@needs_snakemake
def test_check_json_gains_guidance_and_register_then_check_passes(tmp_path):
    config_dir = init_recipe(tmp_path / "study")
    project = config_dir.parents[1]
    (project / "db").mkdir()
    (project / "dvf.py").write_text("# fixture: DeepVirFinder's upstream script, read next to the models\n")
    dbfile = config_dir / "databases.yaml"
    filled = {name: {"path": "db", "version": "x"} for name in yaml.safe_load(dbfile.read_text())}
    filled["virsorter2"] = {"path": str(tmp_path / "not-yet"), "version": "x"}
    dbfile.write_text(yaml.safe_dump(filled))
    first = run_check(config_dir / "config.yaml")
    assert first.returncode == 2
    report = json.loads(first.stdout)
    assert {"missing_paths", "requirements", "validation"} <= set(report)
    assert [item["resource"] for item in report["database_guidance"]] == ["virsorter2"]
    assert "DATABASES: 1 resource(s)" in first.stderr
    source = make_virsorter_dir(tmp_path / "vs2")
    code = run_manager(
        "register",
        "--resource",
        "virsorter2",
        "--source",
        source,
        "--version",
        "vs2-test",
        "--receipt",
        tmp_path / "receipts/vs2.json",
        "--write-config",
        dbfile,
        "--replace",
    )
    assert code == 0
    second = run_check(config_dir / "config.yaml")
    assert second.returncode == 0, second.stderr
    assert json.loads(second.stdout)["database_guidance"] == []


def test_next_steps_point_at_the_new_commands(tmp_path):
    config_dir = init_recipe(tmp_path / "study")
    steps = (config_dir.parents[1] / "NEXT-STEPS.md").read_text()
    for word in ("--write-config", "tool-setup", "build --resource checkv", "register", "--dry-run"):
        assert word in steps


@needs_snakemake
def test_check_names_every_missing_database_of_the_selected_modules_at_once(tmp_path):
    # Before: the first missing database stopped the check, so a project found them one per check.
    config_dir = init_recipe(tmp_path / "study")
    config = config_dir / "config.yaml"
    data = yaml.safe_load(config.read_text())
    data["modules"]["viral_annotation"] = {"enabled": True, "parameters": {"tools": {"genomad": True}}}
    data["modules"]["gene_sharing"] = {"enabled": True}
    config.write_text(yaml.safe_dump(data))
    result = run_check(config)
    assert result.returncode == 2
    assert "ERROR [RES001]" in result.stderr
    for name in ("vibrant", "vibrant_models", "virsorter2", "dvf_models", "checkv", "genomad", "vcontact3"):
        assert f"databases.{name}.path is required by a selected tool" in result.stderr, name
    assert "DATABASES: 7 resource(s)" in result.stderr


@needs_snakemake
def test_a_module_parameter_error_keeps_its_own_code(tmp_path):
    config_dir = init_recipe(tmp_path / "study")
    project = config_dir.parents[1]
    (project / "db").mkdir()
    (project / "dvf.py").write_text("# fixture\n")
    dbfile = config_dir / "databases.yaml"
    dbfile.write_text(
        yaml.safe_dump({name: {"path": "db", "version": "x"} for name in yaml.safe_load(dbfile.read_text())})
    )
    config = config_dir / "config.yaml"
    data = yaml.safe_load(config.read_text())
    data["modules"]["viral_annotation"] = {"enabled": True}  # every tool is off in the template
    config.write_text(yaml.safe_dump(data))
    result = run_check(config)
    assert result.returncode == 2
    assert "ERROR [CFG006]" in result.stderr
    assert "modules.viral_annotation.parameters.tools" in result.stderr
    assert "modules/viral_annotation/rules.smk" in result.stderr


@needs_snakemake
def test_check_lists_a_missing_file_inside_a_database_directory(tmp_path):
    # Before: check passed and plan stopped with Snakemake's MissingInputException for the parquet.
    config_dir = init_recipe(tmp_path / "study")
    project = config_dir.parents[1]
    (project / "db").mkdir()
    (project / "vc3").mkdir()
    (project / "dvf.py").write_text("# fixture\n")
    dbfile = config_dir / "databases.yaml"
    filled = {name: {"path": "db", "version": "x"} for name in yaml.safe_load(dbfile.read_text())}
    filled["vcontact3"] = {"path": "vc3", "version": "232"}
    dbfile.write_text(yaml.safe_dump(filled))
    config = config_dir / "config.yaml"
    data = yaml.safe_load(config.read_text())
    data["modules"]["gene_sharing"] = {"enabled": True}
    config.write_text(yaml.safe_dump(data))
    result = run_check(config)
    assert result.returncode == 2
    missing = json.loads(result.stdout)["missing_paths"]
    assert [Path(path).name for path in missing] == ["RefSeq.232.g2g.parquet"]


def test_register_reuses_verified_receipt_after_config_write_is_interrupted(tmp_path, capsys):
    source = make_virsorter_dir(tmp_path / "vs2")
    target = databases_file(tmp_path)
    receipt = tmp_path / "receipt.json"
    args = [
        "register",
        "--resource",
        "virsorter2",
        "--source",
        source,
        "--version",
        "vs2-test",
        "--receipt",
        receipt,
    ]
    assert run_manager(*args) == 0
    before = receipt.read_bytes()
    assert run_manager(*args, "--reuse-receipt", "--write-config", target) == 0
    assert receipt.read_bytes() == before
    values = yaml.safe_load(target.read_text())["virsorter2"]
    assert values["manifest"] == str(receipt.resolve())
    config = target.read_bytes()
    changed_args = ["vs2-other" if value == "vs2-test" else value for value in args]
    with pytest.raises(SystemExit) as stopped:
        run_manager(*changed_args, "--reuse-receipt", "--write-config", target)
    assert stopped.value.code == 2 and "does not match" in capsys.readouterr().err
    payload = next(path for path in source.rglob("*") if path.is_file())
    payload.write_bytes(payload.read_bytes() + b"changed")
    with pytest.raises(SystemExit) as stopped:
        run_manager(*args, "--reuse-receipt", "--write-config", target)
    assert stopped.value.code == 2 and "differs from its receipt" in capsys.readouterr().err
    assert (target.read_bytes(), receipt.read_bytes()) == (config, before)
