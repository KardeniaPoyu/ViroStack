"""`pipeline.py envs lock` writes deterministic Snakemake pin files from built environments."""

import json
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow/scripts"))
from control.config import ConfigError  # noqa: E402
from control.envlock import (  # noqa: E402
    lock,
    pin_path,
    pin_problems,
    requirement_problem,
    rule_environments,
    status,
)

YAML = "channels:\n- conda-forge\ndependencies:\n- fastp=1.3.4\n"


def built(tmp_path, records):
    repo = tmp_path / "repo"
    (repo / "workflow/envs").mkdir(parents=True)
    (repo / "workflow/envs/fastp.yaml").write_text(YAML)
    (repo / "workflow/envs/smoke.yaml").write_text("fastp: []\n")
    prefix = tmp_path / "envs"
    (prefix / "abc123/conda-meta").mkdir(parents=True)
    (prefix / "abc123.yaml").write_text(YAML)
    for name, record in records.items():
        (prefix / "abc123/conda-meta" / f"{name}.json").write_text(json.dumps(record))
    return repo, prefix


def record(name, subdir="linux-64"):
    url = f"https://conda.anaconda.org/conda-forge/{subdir}/{name}-1.3.4-0.conda"
    return {"name": name, "url": url, "md5": "0" * 32, "subdir": subdir}


def test_lock_writes_an_explicit_spec_once(tmp_path):
    repo, prefix = built(
        tmp_path, {"fastp": record("fastp"), "zlib": record("zlib"), "ca": record("ca", "noarch")}
    )
    [result] = lock(repo, prefix)
    assert (result.state, result.packages) == ("written", 3)
    text = (repo / "workflow/envs/fastp.linux-64.pin.txt").read_text()
    lines = text.splitlines()
    assert lines[1] == "@EXPLICIT" and all(line.endswith("#" + "0" * 32) for line in lines[2:])
    assert [state.state for state in lock(repo, prefix)] == ["unchanged"]
    assert [item.state for item in status(repo)] == ["pinned"]


def test_foreign_platform_or_pip_records_are_refused(tmp_path):
    repo, prefix = built(tmp_path, {"fastp": record("fastp", "osx-arm64"), "pipthing": {"name": "pipthing"}})
    with pytest.raises(ConfigError) as error:
        lock(repo, prefix)
    assert (
        error.value.code == "ENV003"
        and "osx-arm64" in str(error.value)
        and "no download URL" in str(error.value)
    )


def test_unbuilt_environment_is_reported_not_guessed(tmp_path):
    repo, _ = built(tmp_path, {"fastp": record("fastp")})
    [result] = lock(repo, tmp_path / "empty")
    assert result.state == "not_built" and not result.path.exists()


def test_controller_and_smoke_are_not_rule_environments():
    names = {path.stem for path in rule_environments(ROOT)}
    assert "fastp" in names and not names & {"controller", "smoke"}


def test_every_checked_in_pin_file_satisfies_its_yaml():
    """A YAML edited without locking again would be silently overridden by its pin file."""
    problems = {}
    for environment in rule_environments(ROOT):
        pin = pin_path(environment, "linux-64")
        if pin.is_file() and (found := pin_problems(environment, pin)):
            problems[environment.stem] = found
    assert problems == {}
    names = {environment.stem for environment in rule_environments(ROOT)}
    assert [
        p.name for p in (ROOT / "workflow/envs").glob("*.pin.txt") if p.name.split(".")[0] not in names
    ] == []


def test_requirement_matching_follows_conda_rules():
    versions = {"fastp": "1.3.4", "setuptools": "80.9.0", "python": "3.10.18"}
    assert requirement_problem("fastp=1.3.4", versions) is None
    assert requirement_problem("python=3.10", versions) is None
    assert requirement_problem("setuptools<81", versions) is None
    assert "does not satisfy" in requirement_problem("fastp=1.3.5", versions)
    assert "does not satisfy" in requirement_problem("python==3.10", versions)
    assert "not in the pin file" in requirement_problem("megahit=1.2.9", versions)


def test_status_marks_a_pin_stale_after_a_yaml_edit(tmp_path):
    repo, prefix = built(tmp_path, {"fastp": record("fastp"), "zlib": record("zlib")})
    lock(repo, prefix)
    (repo / "workflow/envs/fastp.yaml").write_text(YAML.replace("fastp=1.3.4", "fastp=1.4.0"))
    assert [item.state for item in status(repo)] == ["stale"]


def test_environment_built_from_a_pin_file_is_found(tmp_path):
    """Snakemake keeps HASH_.pin.txt (not HASH_.yaml) beside an environment built from a pin file."""
    from control.smoke import find_prefix

    envs = tmp_path / "workflow/envs"
    envs.mkdir(parents=True)
    (envs / "fastp.yaml").write_text(YAML)
    pin_text = (
        "@EXPLICIT\nhttps://conda.anaconda.org/conda-forge/linux-64/fastp-1.3.4-0.conda#" + "0" * 32 + "\n"
    )
    (envs / "fastp.linux-64.pin.txt").write_text(pin_text)
    prefix = tmp_path / "prefix"
    (prefix / "abc_").mkdir(parents=True)
    (prefix / "abc_.pin.txt").write_text(pin_text)
    (prefix / "zzz_").mkdir()
    (prefix / "zzz_.pin.txt").write_text("@EXPLICIT\nother\n")
    assert find_prefix(prefix, envs / "fastp.yaml") == prefix / "abc_"
