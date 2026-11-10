"""Environment smoke test (P03): command spec, once-per-content caching and coded failures."""

import json
import sys
from pathlib import Path

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "workflow/scripts"))
from control.config import ConfigError
from control.errors import REGISTRY, render_error
from control.smoke import (
    RECORD,
    environment_digest,
    find_prefix,
    load_spec,
    smoke_environments,
)


class FakeConda:
    """Stands in for ``conda run``; records every (prefix, command) and fails chosen commands."""

    def __init__(self, failing=()):
        self.failing = set(failing)
        self.calls = []

    def __call__(self, prefix, command):
        self.calls.append((Path(prefix).name, command))
        if command in self.failing:
            return 1, "ModuleNotFoundError: No module named 'pkg_resources'\n"
        return 0, "ok"


@pytest.fixture
def repo(tmp_path):
    base = tmp_path / "repo"
    (base / "workflow/envs").mkdir(parents=True)
    (base / "workflow/envs/smoke.yaml").write_text(
        yaml.safe_dump(
            {
                "dramv": ["python -c 'import pkg_resources'", "DRAM-v.py --help"],
                "humann": ["humann --version"],
            }
        )
    )
    for name in ("dramv", "humann", "nospec"):
        (base / f"workflow/envs/{name}.yaml").write_text(f"dependencies: [{name}]\n")
    return base


@pytest.fixture
def prefix(tmp_path, repo):
    """A conda prefix the way Snakemake lays it out: HASH.yaml next to HASH/."""
    directory = tmp_path / "envs"
    for index, name in enumerate(("dramv", "humann", "nospec")):
        (directory / f"hash{index}").mkdir(parents=True)
        source = repo / f"workflow/envs/{name}.yaml"
        (directory / f"hash{index}.yaml").write_bytes(source.read_bytes())
    return directory


def paths(repo, *names):
    return [repo / f"workflow/envs/{name}.yaml" for name in names]


def test_shipped_spec_covers_every_rule_environment():
    spec = load_spec(ROOT)
    environments = {path.stem for path in (ROOT / "workflow/envs").glob("*.yaml")}
    environments -= {"smoke", "controller"}
    assert environments - set(spec) == set()
    assert set(spec) - environments == set()


def test_shipped_spec_names_the_p03_checks():
    spec = load_spec(ROOT)
    assert 'python -c "import pkg_resources"' in spec["dramv"]
    assert "DRAM-v.py --help" in spec["dramv"]
    assert "concoct --version" in spec["mag-binning"]
    assert "humann --version" in spec["humann"]


def test_first_use_runs_every_command_and_records_hashes(tmp_path, repo, prefix):
    runner = FakeConda()
    summary = smoke_environments(repo, tmp_path / "proj", prefix, paths(repo, "dramv", "humann"), runner)
    assert summary["tested"] == ["dramv", "humann"]
    assert [call[1] for call in runner.calls] == [
        "python -c 'import pkg_resources'",
        "DRAM-v.py --help",
        "humann --version",
    ]
    record = json.loads((tmp_path / "proj" / RECORD).read_text())
    assert record["dramv"]["passed"] is True
    assert record["dramv"]["digest"] == environment_digest(
        repo / "workflow/envs/dramv.yaml", load_spec(repo)["dramv"]
    )


def test_unchanged_environment_is_not_tested_again(tmp_path, repo, prefix):
    project = tmp_path / "proj"
    smoke_environments(repo, project, prefix, paths(repo, "dramv"), FakeConda())
    again = FakeConda()
    summary = smoke_environments(repo, project, prefix, paths(repo, "dramv"), again)
    assert summary["cached"] == ["dramv"]
    assert again.calls == []


def test_changed_environment_yaml_is_tested_again(tmp_path, repo, prefix):
    project = tmp_path / "proj"
    smoke_environments(repo, project, prefix, paths(repo, "humann"), FakeConda())
    changed = repo / "workflow/envs/humann.yaml"
    changed.write_text("dependencies: [humann, python=3.12]\n")
    (prefix / "hash1.yaml").write_bytes(changed.read_bytes())
    runner = FakeConda()
    summary = smoke_environments(repo, project, prefix, paths(repo, "humann"), runner)
    assert summary["tested"] == ["humann"]
    assert runner.calls == [("hash1", "humann --version")]


def test_failure_is_coded_names_environment_and_command(tmp_path, repo, prefix):
    runner = FakeConda(failing={"DRAM-v.py --help"})
    with pytest.raises(ConfigError) as caught:
        smoke_environments(repo, tmp_path / "proj", prefix, paths(repo, "dramv", "humann"), runner)
    error = caught.value
    assert error.code == "ENV001"
    assert "environment dramv" in str(error)
    assert "DRAM-v.py --help" in str(error)
    assert "humann" not in str(error)
    rendered = render_error(error)
    assert rendered[0].startswith("ERROR [ENV001]")
    assert rendered[1].startswith("NEXT: ")


def test_failed_environment_is_retried_next_time(tmp_path, repo, prefix):
    project = tmp_path / "proj"
    with pytest.raises(ConfigError):
        broken = FakeConda(failing={"DRAM-v.py --help"})
        smoke_environments(repo, project, prefix, paths(repo, "dramv"), broken)
    retry = FakeConda()
    summary = smoke_environments(repo, project, prefix, paths(repo, "dramv"), retry)
    assert summary["tested"] == ["dramv"]
    assert retry.calls


def test_environment_without_spec_is_reported_not_failed(tmp_path, repo, prefix):
    runner = FakeConda()
    summary = smoke_environments(repo, tmp_path / "proj", prefix, paths(repo, "nospec"), runner)
    assert summary["no_spec"] == ["nospec"]
    assert runner.calls == []


def test_missing_created_environment_is_coded(tmp_path, repo):
    with pytest.raises(ConfigError) as caught:
        smoke_environments(repo, tmp_path / "proj", tmp_path / "empty", paths(repo, "dramv"), FakeConda())
    assert caught.value.code == "ENV002"


def test_find_prefix_matches_by_content(prefix, repo):
    found = find_prefix(prefix, repo / "workflow/envs/humann.yaml")
    assert found is not None and found.name == "hash1"
    other = repo / "workflow/envs/other.yaml"
    other.write_text("dependencies: [other]\n")
    assert find_prefix(prefix, other) is None


def test_new_codes_are_registered():
    for code in ("ENV001", "ENV002", "RUN005", "RUN006", "RUN007"):
        assert code in REGISTRY
