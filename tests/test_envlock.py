"""`pipeline.py envs lock` writes deterministic Snakemake pin files from built environments."""

import json
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow/scripts"))
from control.config import ConfigError  # noqa: E402
from control.envlock import lock, rule_environments, status  # noqa: E402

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
    url = f"https://conda.anaconda.org/conda-forge/{subdir}/{name}-1.0-0.conda"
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
