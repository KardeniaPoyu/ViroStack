"""Install ViroStack's skills for coding assistants as small pointer skills.

A pointer skill is one short SKILL.md with the real skill's name and description and the path of
the full skill in this checkout. The assistant loads only the description until the skill is
needed, then reads the full SKILL.md and its references from the checkout, so links resolve and
the instructions always match the code that runs. Copying the skill folder instead would break
its relative links and go stale when the checkout is updated.
"""

from __future__ import annotations

import re
from dataclasses import dataclass
from pathlib import Path

MARKER = "<!-- virostack pointer skill -->"
TARGETS = {
    "claude": Path("~/.claude/skills"),
    "agents": Path("~/.agents/skills"),
    "codex-legacy": Path("~/.codex/skills"),
}
DEFAULT_TARGETS = ("claude", "agents")


@dataclass(frozen=True)
class Skill:
    name: str
    description: str
    path: Path


@dataclass(frozen=True)
class Installed:
    target: str
    skill: str
    path: Path
    state: str  # installed, updated, unchanged, current, missing, stale, foreign


def front_matter(skill_md: Path) -> dict[str, str]:
    text = skill_md.read_text()
    match = re.match(r"---\n(.*?)\n---\n", text, flags=re.S)
    if not match:
        raise ValueError(f"{skill_md} has no front matter")
    fields = {}
    for line in match.group(1).splitlines():
        key, _, value = line.partition(":")
        fields[key.strip()] = value.strip()
    return fields


def repository_skills(repo: Path) -> list[Skill]:
    skills = []
    for skill_md in sorted((repo / "skills").glob("*/SKILL.md")):
        fields = front_matter(skill_md)
        skills.append(Skill(fields["name"], fields["description"], skill_md.resolve()))
    return skills


def pointer_text(skill: Skill) -> str:
    return (
        f"---\nname: {skill.name}\ndescription: {skill.description}\n---\n\n{MARKER}\n\n"
        f"The full skill lives in a ViroStack checkout:\n\n    {skill.path}\n\n"
        "Read that file now and follow it. Resolve its links relative to that file, and run\n"
        "commands from the checkout two levels above it. If the path does not exist, the checkout\n"
        "moved: tell the user to run `python scripts/pipeline.py skills install` in the checkout.\n"
    )


def destination(target: str, root: Path | None, skill: Skill) -> Path:
    base = root if root is not None else TARGETS[target].expanduser()
    return base / skill.name / "SKILL.md"


def inspect(repo: Path, targets: tuple[str, ...], root: Path | None = None) -> list[Installed]:
    """State of each pointer skill without writing anything."""
    found = []
    for target in targets:
        for skill in repository_skills(repo):
            path = destination(target, root, skill)
            if not path.is_file():
                state = "missing"
            elif MARKER not in path.read_text():
                state = "foreign"
            elif path.read_text() == pointer_text(skill):
                state = "current"
            else:
                state = "stale"
            found.append(Installed(target, skill.name, path, state))
    return found


def install(repo: Path, targets: tuple[str, ...], root: Path | None = None) -> list[Installed]:
    """Write pointer skills; a SKILL.md that is not a ViroStack pointer is left untouched."""
    done = []
    for item in inspect(repo, targets, root):
        skill = next(s for s in repository_skills(repo) if s.name == item.skill)
        if item.state == "foreign":
            done.append(item)
            continue
        if item.state == "current":
            done.append(Installed(item.target, item.skill, item.path, "unchanged"))
            continue
        item.path.parent.mkdir(parents=True, exist_ok=True)
        item.path.write_text(pointer_text(skill))
        state = "installed" if item.state == "missing" else "updated"
        done.append(Installed(item.target, item.skill, item.path, state))
    return done


def report(items: list[Installed]) -> list[str]:
    lines = [f"{item.state:9} {item.skill:16} {item.path}" for item in items]
    if any(item.state == "foreign" for item in items):
        lines.append("foreign: a different skill with this name already exists there; it was not changed.")
    if any(item.state in ("installed", "updated") for item in items):
        lines.append("Restart the assistant (or open a new session) so it discovers the skills.")
    return lines
