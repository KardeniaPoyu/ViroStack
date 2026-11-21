"""Command construction for resources that a tool prepares with its own setup command.

Nothing here runs a process. ``manage.py tool-setup`` executes the commands built here under the
resource rules (fresh staging, lock, verification, schema 2 receipt). Only named setups are
supported; configuration never supplies a shell command.
"""

from __future__ import annotations

import hashlib
import re
import shutil
from dataclasses import dataclass
from pathlib import Path
from typing import Callable

import yaml


class ToolSetupError(ValueError):
    """The requested tool setup is unsupported or cannot be built safely."""


@dataclass(frozen=True)
class ToolSetup:
    resource: str
    environment: str
    package: str
    supported: bool
    summary: str
    manual: str
    # Folders the setup's own scheduler leaves in the data folder: moved to the logs (records) or
    # removed when empty (empty), so the registered resource holds only the tool's data.
    records: tuple[str, ...] = ()
    empty: tuple[str, ...] = ()


TOOL_SETUPS: dict[str, ToolSetup] = {
    "virsorter2": ToolSetup(
        resource="virsorter2",
        environment="virsorter2",
        package="virsorter",
        supported=True,
        summary="VirSorter2 downloads its own HMM/model database with `virsorter setup`.",
        manual="",
        # `virsorter setup` runs Snakemake in the database folder (`.snakemake/`) and passes
        # `--conda-prefix <db>/conda_envs`, which stays empty with --skip-deps-install.
        records=(".snakemake",),
        empty=("conda_envs",),
    ),
    "vibrant": ToolSetup(
        resource="vibrant",
        environment="vibrant",
        package="vibrant",
        supported=False,
        summary="VIBRANT downloads its own databases and models with `download-db.sh`.",
        manual=(
            "VIBRANT's setup writes into its own installation, so this manager cannot yet place it in a "
            "fresh versioned directory. Run it by hand as described in the acquisition guide, then "
            "register the HMM directory and the model directory with `register --write-config`."
        ),
    ),
}
CONDA_CANDIDATES = ("conda", "mamba", "micromamba")
LABEL_PATTERN = re.compile(r"[A-Za-z0-9][A-Za-z0-9_.-]*")


def tool_setup_for(resource: str) -> ToolSetup:
    if resource not in TOOL_SETUPS:
        known = ", ".join(sorted(TOOL_SETUPS))
        raise ToolSetupError(
            f"{resource} has no tool-setup route (tool-setup resources: {known}); "
            "use plan/fetch/build for automatic recipes or register for existing data"
        )
    return TOOL_SETUPS[resource]


def env_file(repo: Path, setup: ToolSetup) -> Path:
    from control.modules import environment_path  # workflow/envs or a module directory's envs/

    path = environment_path(Path(repo), setup.environment)
    if not path.is_file():
        raise ToolSetupError(f"Environment specification is missing: {path}")
    return path


def env_prefix(root: Path, setup: ToolSetup, spec_file: Path) -> Path:
    """An explicit prefix under the reference root, keyed by the specification bytes."""
    digest = hashlib.sha256(spec_file.read_bytes()).hexdigest()[:12]
    return Path(root) / ".tool-envs" / f"{setup.environment}-{digest}"


def pinned_version(spec_file: Path, package: str) -> str | None:
    data = yaml.safe_load(spec_file.read_text()) or {}
    for item in data.get("dependencies", []):
        match = re.fullmatch(rf"{re.escape(package)}=+([0-9][^=\s]*)", str(item))
        if match:
            return match.group(1)
    return None


def default_label(spec_file: Path, setup: ToolSetup, stamp: str) -> str:
    """Tool pin plus preparation date; upstream does not version these databases."""
    pin = pinned_version(spec_file, setup.package) or setup.package
    return f"{pin}-setup{stamp}"


def validate_label(label: str) -> str:
    if not LABEL_PATTERN.fullmatch(label):
        raise ToolSetupError(f"Unsafe version label: {label!r}")
    return label


def find_conda(explicit: str | None, which: Callable[[str], str | None] | None = None) -> str | None:
    if explicit:
        return explicit
    lookup = which or shutil.which
    for name in CONDA_CANDIDATES:
        found = lookup(name)
        if found:
            return found
    return None


def create_command(conda: str, prefix: Path, spec_file: Path) -> list[str]:
    if Path(conda).name.startswith("micromamba"):
        return [conda, "create", "-y", "-p", str(prefix), "-f", str(spec_file)]
    return [conda, "env", "create", "-y", "-p", str(prefix), "-f", str(spec_file)]


def run_command(conda: str, prefix: Path, argv: list[str]) -> list[str]:
    if Path(conda).name.startswith("micromamba"):
        return [conda, "run", "-p", str(prefix), *argv]
    return [conda, "run", "-p", str(prefix), "--no-capture-output", *argv]


def setup_argv(setup: ToolSetup, target: Path, threads: int) -> list[str]:
    if setup.resource == "virsorter2":
        # --skip-deps-install: VirSorter2 runs with --use-conda-off in the pinned environment, so it needs
        # no environment of its own, and none is solved into the database folder.
        return ["virsorter", "setup", "-d", str(target), "--skip-deps-install", "-j", str(threads)]
    raise ToolSetupError(setup.manual or f"{setup.resource} setup is not scriptable")


def tidy_output(setup: ToolSetup, data: Path, records: Path) -> list[str]:
    """Move the setup scheduler's records out of the data folder; returns what was moved or removed.

    A non-empty `empty` folder means the setup installed something there (for VirSorter2: its own
    environments), which this resource must not contain.
    """
    done = []
    for name in setup.empty:
        folder = Path(data) / name
        if folder.is_symlink() or (folder.exists() and not folder.is_dir()):
            raise ToolSetupError(f"{folder} is not a plain folder")
        if folder.is_dir():
            if any(folder.iterdir()):
                raise ToolSetupError(
                    f"{setup.resource} setup wrote into {folder}; the resource must hold only the tool's data"
                )
            folder.rmdir()
            done.append(f"removed empty {name}/")
    for name in setup.records:
        item = Path(data) / name
        if item.exists() or item.is_symlink():
            target = Path(records) / name
            if target.exists() or target.is_symlink():
                raise ToolSetupError(f"Setup records already exist: {target}")
            target.parent.mkdir(parents=True, exist_ok=True)
            item.rename(target)
            done.append(f"moved {name} to {target}")
    return done


def build_plan(
    repo: Path,
    setup: ToolSetup,
    root: Path,
    label: str,
    threads: int,
    conda: str | None,
) -> dict:
    """Every path and command of one setup; reads the filesystem but changes nothing."""
    spec_file = env_file(repo, setup)
    prefix = env_prefix(root, setup, spec_file)
    stage = Path(root) / ".staging" / f"{setup.resource}-{label}"
    final = Path(root) / setup.resource / label
    exe = conda or "conda"
    create = None if (prefix / "conda-meta").is_dir() else create_command(exe, prefix, spec_file)
    return {
        "resource": setup.resource,
        "version": label,
        "environment_spec": str(spec_file),
        "environment_prefix": str(prefix),
        "staging": str(stage),
        "destination": str(final / "data"),
        "manifest": str(final / "manifest.json"),
        "conda": conda,
        "create_environment": create,
        "setup_command": run_command(exe, prefix, setup_argv(setup, stage / "data", threads)),
        "log": str(Path(root) / ".logs" / f"{setup.resource}-{label}.log"),
        "execution": "not_run",
    }
