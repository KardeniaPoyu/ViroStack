import json
import shlex
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow/scripts"))
from control.identity import IdentityError
from control.profile import verify_effective_adapters, verify_profile
from control.release import create_release


def binding_fixture(tmp_path):
    repo = tmp_path / "repo"
    for rel in (
        "workflow/Snakefile",
        "scripts/pipeline.py",
        "profiles/slurm-generic/submit.py",
        "profiles/slurm-generic/status-sacct.sh",
        "profiles/slurm-generic/jobscript.sh",
    ):
        path = repo / rel
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text("# source\n")
    release_a = create_release(repo, tmp_path / "releases")
    (repo / "profiles/slurm-generic/submit.py").write_text("# changed\n")
    release_b = create_release(repo, tmp_path / "releases")
    record = json.loads((release_a / "release.json").read_text())
    names = (
        "profiles/slurm-generic/submit.py",
        "profiles/slurm-generic/status-sacct.sh",
        "profiles/slurm-generic/jobscript.sh",
    )
    binding = {
        "schema_version": 1,
        "release_id": record["release_id"],
        "release_root": str(release_a),
        "adapter_files": {name: record["files"][name] for name in names},
        "python": sys.executable,
    }
    profile = tmp_path / "profile"
    profile.mkdir()
    (profile / "profile-binding.json").write_text(json.dumps(binding))
    config = {
        "executor": "cluster-generic",
        "cluster-generic-submit-cmd": shlex.join([sys.executable, str(release_a / names[0])]),
        "cluster-generic-status-cmd": shlex.join(["bash", str(release_a / names[1])]),
        "cluster-generic-cancel-cmd": "scancel",
        "jobscript": str(release_a / names[2]),
        "jobs": 9,
    }
    (profile / "config.yaml").write_text(yaml.safe_dump(config))
    return profile, release_a, release_b, config


def test_binding_rejects_other_release_and_preserves_resources(tmp_path):
    profile, release_a, release_b, config = binding_fixture(tmp_path)
    before = (profile / "config.yaml").read_bytes()
    assert verify_profile(profile, release_a)
    with pytest.raises(IdentityError, match="different release"):
        verify_profile(profile, release_b)
    assert (profile / "config.yaml").read_bytes() == before
    assert yaml.safe_load(before)["jobs"] == 9


def test_effective_settings_must_use_this_releases_adapters(tmp_path):
    profile, release, _, config = binding_fixture(tmp_path)
    settings = SimpleNamespace(
        submit_cmd=config["cluster-generic-submit-cmd"],
        status_cmd=config["cluster-generic-status-cmd"],
        cancel_cmd="scancel",
    )
    verify_effective_adapters(release, settings, config["jobscript"])
    with pytest.raises(IdentityError, match="not this release"):
        verify_effective_adapters(release, settings, "/tmp/other")
    settings.submit_cmd = "/tmp/unverified-submit"
    with pytest.raises(IdentityError, match="not this release"):
        verify_effective_adapters(release, settings, config["jobscript"])


def test_unbound_and_tampered_generic_adapter_are_rejected(tmp_path):
    profile, release, _, config = binding_fixture(tmp_path)
    (profile / "profile-binding.json").unlink()
    with pytest.raises(IdentityError, match="missing"):
        verify_profile(profile, release)
    profile2 = tmp_path / "profile2"
    profile2.mkdir()
    (profile2 / "config.yaml").write_text(yaml.safe_dump({"executor": "local"}))
    assert not verify_profile(profile2, release)


def test_pipeline_run_rejects_profile_from_different_release(tmp_path, monkeypatch, capsys):
    import importlib.util

    profile, release_a, release_b, _ = binding_fixture(tmp_path)
    spec = importlib.util.spec_from_file_location("pipeline_profile_test", ROOT / "scripts/pipeline.py")
    pipeline = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(pipeline)
    ctx = SimpleNamespace(
        project=tmp_path,
        run=tmp_path / "run",
        input_paths=set(),
        sample_rows={},
        work=lambda *parts: str(tmp_path / "run/work/tmp"),
        config={"modules": {"report": {"enabled": True}}},
        enabled=lambda name: True,
        needs_native_runtime=lambda: False,
    )
    monkeypatch.setattr(pipeline, "inspect_configuration", lambda source, args: (ctx, {"missing_paths": []}))
    monkeypatch.setattr(pipeline, "freeze_configuration", lambda ctx: tmp_path / "frozen.yaml")
    monkeypatch.setattr(pipeline, "create_release", lambda repo, out: release_b)
    monkeypatch.setattr(pipeline, "snakemake", lambda *args: ["snakemake"])
    calls = []
    monkeypatch.setattr(pipeline.subprocess, "call", lambda command, **options: calls.append(command) or 0)
    args = ["run", "--config", str(tmp_path / "input.yaml"), "--profile", str(profile)]
    assert pipeline.main(args) == 2
    assert "different release" in capsys.readouterr().err
    assert not calls
    monkeypatch.setattr(pipeline, "create_release", lambda repo, out: release_a)
    assert pipeline.main(args) == 0
    assert calls and str(profile) in calls[0]


def test_pipeline_from_frozen_release_keeps_bound_location(tmp_path, monkeypatch):
    import importlib.util

    profile, release_a, _, _ = binding_fixture(tmp_path)
    spec = importlib.util.spec_from_file_location(
        "pipeline_frozen_profile_test", ROOT / "scripts/pipeline.py"
    )
    pipeline = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(pipeline)
    ctx = SimpleNamespace(
        project=tmp_path,
        run=tmp_path / "run",
        input_paths=set(),
        sample_rows={},
        work=lambda *parts: str(tmp_path / "run/work/tmp"),
        config={"modules": {"report": {"enabled": True}}},
        enabled=lambda name: True,
        needs_native_runtime=lambda: False,
    )
    monkeypatch.setattr(pipeline, "REPO", release_a)
    monkeypatch.setattr(pipeline, "inspect_configuration", lambda source, args: (ctx, {"missing_paths": []}))
    monkeypatch.setattr(pipeline, "freeze_configuration", lambda ctx: tmp_path / "frozen.yaml")
    monkeypatch.setattr(pipeline, "create_release", lambda *args: pytest.fail("release must be reused"))
    seen = []
    monkeypatch.setattr(pipeline, "snakemake", lambda repo, *args: seen.append(repo) or ["snakemake"])
    monkeypatch.setattr(pipeline.subprocess, "call", lambda command, **options: 0)
    assert pipeline.main(["run", "--config", str(tmp_path / "input.yaml"), "--profile", str(profile)]) == 0
    assert seen == [release_a]


def test_profile_commands_must_match_bound_adapter(tmp_path):
    profile, release, _, config = binding_fixture(tmp_path)
    config["jobscript"] = "/tmp/other"
    (profile / "config.yaml").write_text(yaml.safe_dump(config))
    with pytest.raises(IdentityError, match="commands differ"):
        verify_profile(profile, release)


def test_run_refuses_missing_resources_before_freezing_anything(tmp_path, monkeypatch, capsys):
    import importlib.util

    spec = importlib.util.spec_from_file_location("pipeline_preflight", ROOT / "scripts/pipeline.py")
    pipeline = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(pipeline)
    config = tmp_path / "config.yaml"
    config.write_text("{}")
    monkeypatch.setattr(
        pipeline,
        "inspect_configuration",
        lambda source, args: (object(), {"missing_paths": ["/absent/checkv"]}),
    )
    monkeypatch.setattr(pipeline, "create_release", lambda *a: (_ for _ in ()).throw(AssertionError("froze")))
    assert pipeline.main(["run", "--config", str(config)]) == 2
    error = capsys.readouterr().err
    assert "/absent/checkv" in error and "NEXT:" in error


def test_cores_follow_profile_unless_given():
    import importlib.util
    from types import SimpleNamespace

    spec = importlib.util.spec_from_file_location("pipeline_cores", ROOT / "scripts/pipeline.py")
    pipeline = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(pipeline)
    assert pipeline.cores_option(SimpleNamespace(cores=None, profile=Path("p"))) == []
    assert pipeline.cores_option(SimpleNamespace(cores=None, profile=None)) == ["--cores", "1"]
    assert pipeline.cores_option(SimpleNamespace(cores=8, profile=Path("p"))) == ["--cores", "8"]
