"""Lock rule environments: write Snakemake pin files from environments known to work.

An environment YAML in ``workflow/envs/`` states what a rule needs (tool and version). A pin file
next to it, ``NAME.linux-64.pin.txt``, is the exact result: every package's download URL and MD5,
as Conda installed it. When a pin file exists, Snakemake creates the environment from it with
``conda create --file`` (no dependency solving, identical packages everywhere) and falls back to
the YAML only if that fails. YAML plus pin file is the declarative record of an environment.

``lock`` reads the ``conda-meta`` records of environments Snakemake already built under a
``--conda-prefix`` (for example the ones every verification ran with) and writes the pin files.
The content is deterministic, so locking unchanged environments again changes nothing.
"""

from __future__ import annotations

import json
from dataclasses import dataclass
from pathlib import Path

from control.config import ConfigError
from control.smoke import find_prefix

NOT_RULE_ENVIRONMENTS = {"controller", "smoke"}


@dataclass(frozen=True)
class Locked:
    name: str
    state: str  # written, unchanged, not_built, pinned, unpinned
    path: Path
    packages: int = 0


def rule_environments(repo: Path) -> list[Path]:
    return sorted(
        path for path in (repo / "workflow/envs").glob("*.yaml") if path.stem not in NOT_RULE_ENVIRONMENTS
    )


def pin_path(environment: Path, platform: str) -> Path:
    return environment.with_name(f"{environment.stem}.{platform}.pin.txt")


def pin_text(prefix: Path, platform: str) -> tuple[str, int]:
    """Explicit Conda spec of a built environment; refuses records it cannot pin exactly."""
    lines, problems = [], []
    for meta in sorted((prefix / "conda-meta").glob("*.json")):
        record = json.loads(meta.read_text())
        url, md5, subdir = record.get("url"), record.get("md5"), record.get("subdir")
        if not url or not md5:
            problems.append(f"{meta.name}: no download URL or MD5 recorded")
        elif subdir not in (platform, "noarch"):
            problems.append(f"{meta.name}: built for {subdir}, not {platform}")
        else:
            lines.append(f"{url}#{md5}")
    if problems:
        raise ConfigError(
            f"Environment {prefix} cannot be pinned exactly: " + "; ".join(problems[:5]), code="ENV003"
        )
    if not lines:
        raise ConfigError(f"Environment {prefix} has no Conda package records", code="ENV003")
    header = f"# Exact packages for {platform}; written by `pipeline.py envs lock`. Edit the YAML, not this file.\n"
    return header + "@EXPLICIT\n" + "\n".join(lines) + "\n", len(lines)


def lock(
    repo: Path, conda_prefix: Path, platform: str = "linux-64", only: list[str] | None = None
) -> list[Locked]:
    results = []
    for environment in rule_environments(repo):
        if only and environment.stem not in only:
            continue
        target = pin_path(environment, platform)
        prefix = find_prefix(conda_prefix, environment)
        if prefix is None:
            results.append(Locked(environment.stem, "not_built", target))
            continue
        text, count = pin_text(prefix, platform)
        if target.is_file() and target.read_text() == text:
            results.append(Locked(environment.stem, "unchanged", target, count))
            continue
        target.write_text(text)
        results.append(Locked(environment.stem, "written", target, count))
    return results


def status(repo: Path, platform: str = "linux-64") -> list[Locked]:
    results = []
    for environment in rule_environments(repo):
        target = pin_path(environment, platform)
        if target.is_file():
            count = sum(
                1 for line in target.read_text().splitlines() if line and not line.startswith(("#", "@"))
            )
            results.append(Locked(environment.stem, "pinned", target, count))
        else:
            results.append(Locked(environment.stem, "unpinned", target))
    return results


def report(items: list[Locked]) -> list[str]:
    lines = [f"{item.state:9} {item.name:16} {item.packages:4} packages  {item.path.name}" for item in items]
    if any(item.state == "not_built" for item in items):
        lines.append(
            "not_built: no environment for this YAML under the prefix; build it first with "
            "`pipeline.py prepare --config CONFIG --execute --conda-prefix PREFIX`."
        )
    if any(item.state == "written" for item in items):
        lines.append(
            "Pin files are part of the code release: commit them, and note in CHANGELOG.md that the "
            "environments are now locked. New runs build from them; existing runs keep their environments."
        )
    return lines
