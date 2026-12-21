"""First-use smoke test of Conda environments: an environment that solves must also start.

``workflow/envs/smoke.yaml`` (and a module directory's ``smoke.yaml`` for the module's own
environments) maps an environment name to shell commands. After
``pipeline.py prepare --execute`` creates the environments, each selected one runs its commands
inside the environment. The outcome is recorded per environment together with the content hash of
the environment YAML and of its commands, so an unchanged environment is tested once.
"""

from __future__ import annotations

import hashlib
import json
import shutil
import subprocess
from datetime import datetime, timezone
from pathlib import Path
from typing import Callable

import yaml

from control.config import ConfigError
from control.modules import module_files

SPEC = "workflow/envs/smoke.yaml"
RECORD = ".workflow/environments/smoke.json"
TIMEOUT_SECONDS = 300
TAIL_CHARS = 600
Runner = Callable[[Path, str], tuple[int, str]]


def load_spec(repo: Path) -> dict[str, list[str]]:
    """Smoke commands of ``workflow/envs/smoke.yaml`` and of each module's ``smoke.yaml``."""
    spec = read_spec(Path(repo) / SPEC)
    for path in module_files(repo, "smoke.yaml"):
        for name, commands in read_spec(path).items():
            if name in spec:
                raise ConfigError(f"{path}: smoke commands for {name} are already defined", code="CFG006")
            spec[name] = commands
    return spec


def read_spec(path: Path) -> dict[str, list[str]]:
    try:
        spec = yaml.safe_load(path.read_text())
    except (OSError, yaml.YAMLError) as exc:
        raise ConfigError(f"Cannot read environment smoke spec {path}: {exc}", code="CFG001") from exc
    valid = isinstance(spec, dict) and all(
        isinstance(commands, list) and commands and all(isinstance(item, str) for item in commands)
        for commands in spec.values()
    )
    if not valid:
        raise ConfigError(f"{path} must map environment names to nonempty command lists", code="CFG006")
    return spec


def environment_digest(environment_yaml: Path, commands: list[str]) -> str:
    """Identity of what was tested: the environment bytes, its post-deployment script (which can
    change what is installed) and the commands run in it."""
    environment_yaml = Path(environment_yaml)
    sha = hashlib.sha256()
    sha.update(environment_yaml.read_bytes())
    sha.update(b"\0")
    deploy = environment_yaml.with_name(environment_yaml.stem + ".post-deploy.sh")
    if deploy.is_file():
        sha.update(deploy.read_bytes())
        sha.update(b"\0")
    sha.update(json.dumps(commands).encode())
    return sha.hexdigest()


def find_prefix(conda_prefix: Path, environment_yaml: Path) -> Path | None:
    """The folder Snakemake built for an environment, matched by the copy it keeps beside it.

    Built from the YAML, Snakemake keeps ``HASH.yaml``; built from a pin file
    (``NAME.PLATFORM.pin.txt`` next to the YAML), it keeps ``HASH.pin.txt`` instead.
    """
    environment_yaml = Path(environment_yaml)
    wanted = [(".yaml", environment_yaml.read_bytes())]
    for pin in sorted(environment_yaml.parent.glob(f"{environment_yaml.stem}.*.pin.txt")):
        wanted.append((".pin.txt", pin.read_bytes()))
    for suffix, content in wanted:
        for copy in sorted(Path(conda_prefix).glob(f"*{suffix}")):
            directory = copy.with_name(copy.name[: -len(suffix)])
            if directory.is_dir() and copy.read_bytes() == content:
                return directory
    return None


def conda_runner(prefix: Path, command: str) -> tuple[int, str]:
    """Run one command inside an environment prefix; returns exit status and combined output."""
    executable = shutil.which("conda") or shutil.which("mamba")
    if not executable:
        raise ConfigError("conda is not on PATH; cannot run the environment smoke test", code="CFG003")
    full = [executable, "run", "--no-capture-output", "-p", str(prefix), "bash", "-c", command]
    try:
        result = subprocess.run(full, capture_output=True, text=True, timeout=TIMEOUT_SECONDS)
    except subprocess.TimeoutExpired:
        return 124, f"timed out after {TIMEOUT_SECONDS} s"
    return result.returncode, result.stdout + result.stderr


def read_record(path: Path) -> dict:
    try:
        data = json.loads(Path(path).read_text())
    except (OSError, ValueError):
        return {}
    return data if isinstance(data, dict) else {}


def write_record(path: Path, record: dict) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(".tmp")
    temporary.write_text(json.dumps(record, indent=2, sort_keys=True) + "\n")
    temporary.replace(path)


def smoke_one(commands: list[str], prefix: Path, runner: Runner) -> dict:
    failures = []
    for command in commands:
        code, output = runner(prefix, command)
        if code != 0:
            failures.append({"command": command, "exit": code, "output": output[-TAIL_CHARS:]})
    return {
        "commands": commands,
        "passed": not failures,
        "failures": failures,
        "checked": datetime.now(timezone.utc).isoformat(),
        "prefix": str(prefix),
    }


def failure_message(failed: dict[str, dict]) -> str:
    lines = []
    for name, entry in sorted(failed.items()):
        for failure in entry["failures"]:
            tail = failure["output"].strip().splitlines()[-3:]
            lines.append(
                f"environment {name}: `{failure['command']}` exited {failure['exit']}: " + " | ".join(tail)
            )
    return "Environment smoke test failed:\n  " + "\n  ".join(lines)


def smoke_environments(
    repo: Path,
    project: Path,
    conda_prefix: Path,
    environment_paths: list[Path],
    runner: Runner = conda_runner,
) -> dict:
    """Smoke-test the selected environments once per content; raise ENV001 naming every failure."""
    spec = load_spec(repo)
    record_path = Path(project) / RECORD
    record = read_record(record_path)
    summary: dict[str, list[str]] = {"tested": [], "cached": [], "no_spec": []}
    failed: dict[str, dict] = {}
    for path in sorted({Path(item) for item in environment_paths}):
        name = path.stem
        if name not in spec:
            summary["no_spec"].append(name)
            continue
        digest = environment_digest(path, spec[name])
        previous = record.get(name)
        if previous and previous.get("digest") == digest and previous.get("passed"):
            summary["cached"].append(name)
            continue
        prefix = find_prefix(conda_prefix, path)
        if prefix is None:
            raise ConfigError(f"Created environment for {name} not found under {conda_prefix}", code="ENV002")
        entry = {**smoke_one(spec[name], prefix, runner), "digest": digest}
        record[name] = entry
        summary["tested"].append(name)
        if not entry["passed"]:
            failed[name] = entry
    write_record(record_path, record)
    if failed:
        raise ConfigError(failure_message(failed), code="ENV001")
    return summary
