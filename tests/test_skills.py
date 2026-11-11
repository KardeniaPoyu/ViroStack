"""Skills stay small, linked and truthful: every command they show exists with those flags."""

import argparse
import importlib.util
import re
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
SKILLS = sorted(path.parent for path in (ROOT / "skills").glob("*/SKILL.md"))
MAX_SKILL_LINES = 90
MAX_REFERENCE_LINES = 160
LINK = re.compile(r"\]\((references/[^)#]+)(?:#[^)]*)?\)")
PIPELINE = re.compile(r"scripts/pipeline\.py\s+([a-z][a-z-]*)")  # SUBCOMMAND placeholders skip
MANAGER = re.compile(r"databases/manage\.py\s+([a-z][a-z-]*)")
FLAG = re.compile(r"(?<![\w-])(--[a-z][a-z0-9-]*)")
VERSION = re.compile(r"\b\d+\.\d+\.\d+\b")
# A command ends at a shell separator, a closing backtick or the end of the (joined) line.
COMMAND_END = re.compile(r"`|\|\||&&|[|;>]")


class Captured(Exception):
    def __init__(self, parser):
        super().__init__("parser captured")
        self.parser = parser


def capture_parser(relative):
    """The argparse parser a script's main() builds, without running the script."""
    spec = importlib.util.spec_from_file_location("skills_" + Path(relative).stem, ROOT / relative)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)

    def stop(self, args=None, namespace=None):
        raise Captured(self)

    original = argparse.ArgumentParser.parse_args
    argparse.ArgumentParser.parse_args = stop
    try:
        module.main([])
    except Captured as captured:
        return captured.parser
    finally:
        argparse.ArgumentParser.parse_args = original
    raise AssertionError(f"{relative} did not build a parser")


def options(parser):
    """Option strings of a parser and of its nested subcommands (for example `intake scan`)."""
    flags = {flag for action in parser._actions for flag in action.option_strings}
    for action in parser._actions:
        if isinstance(action, argparse._SubParsersAction):
            for sub in action.choices.values():
                flags |= options(sub)
    return flags


def pipeline_flags():
    """Subcommand -> its option strings."""
    parser = capture_parser("scripts/pipeline.py")
    choices = next(a for a in parser._actions if isinstance(a, argparse._SubParsersAction)).choices
    return {name: options(sub) for name, sub in choices.items()}


def manager_flags():
    """(actions, option strings) of the database manager; options are shared by every action."""
    parser = capture_parser("workflow/scripts/databases/manage.py")
    action = next(a for a in parser._actions if a.dest == "action")
    return set(action.choices), options(parser)


def skill_files():
    return sorted(path for skill in SKILLS for path in skill.rglob("*.md"))


def commands(path, pattern):
    """(subcommand, text after it) for each match; backslash continuations are joined first."""
    text = path.read_text().replace("\\\n", " ")
    for line in text.splitlines():
        for match in pattern.finditer(line):
            rest = COMMAND_END.split(line[match.end() :], maxsplit=1)[0]
            yield match.group(1), rest


def outside_text_blocks(path):
    """The file without ```text fenced blocks (example program output)."""
    kept, skipping = [], False
    for line in path.read_text().splitlines():
        stripped = line.strip()
        if stripped.startswith("```"):
            skipping = stripped == "```text" if not skipping else False
            continue
        if not skipping:
            kept.append(line)
    return "\n".join(kept)


def test_there_are_two_skills():
    assert [skill.name for skill in SKILLS] == ["virome-maintain", "virome-use"]


@pytest.mark.parametrize("skill", SKILLS, ids=lambda path: path.name)
def test_references_and_links_match(skill):
    linked = {match for match in LINK.findall((skill / "SKILL.md").read_text())}
    existing = {f"references/{path.name}" for path in (skill / "references").glob("*.md")}
    assert existing, "each skill has reference files"
    assert sorted(linked - existing) == [], "linked but missing"
    assert sorted(existing - linked) == [], "reference not linked from SKILL.md"


@pytest.mark.parametrize("skill", SKILLS, ids=lambda path: path.name)
def test_sizes(skill):
    assert len((skill / "SKILL.md").read_text().splitlines()) <= MAX_SKILL_LINES
    for path in (skill / "references").glob("*.md"):
        assert len(path.read_text().splitlines()) <= MAX_REFERENCE_LINES, path.name


@pytest.mark.parametrize("skill", SKILLS, ids=lambda path: path.name)
def test_references_start_with_purpose(skill):
    for path in (skill / "references").glob("*.md"):
        head = path.read_text()[:1500]
        assert "Read this when" in head and "You need" in head, path.name


def test_pipeline_commands_use_real_subcommands_and_flags():
    known = pipeline_flags()
    problems = []
    for path in skill_files():
        for sub, rest in commands(path, PIPELINE):
            if sub not in known:
                problems.append(f"{path.name}: unknown subcommand {sub}")
                continue
            # Words after a standalone `--` are native Snakemake flags (control/native.py).
            own = rest.split(" -- ", 1)[0]
            for flag in FLAG.findall(own):
                if flag not in known[sub]:
                    problems.append(f"{path.name}: {sub} has no {flag}")
    assert problems == []


def test_manager_commands_use_real_actions_and_flags():
    actions, flags = manager_flags()
    problems = []
    for path in skill_files():
        for action, rest in commands(path, MANAGER):
            if action not in actions:
                problems.append(f"{path.name}: unknown action {action}")
            unknown = [flag for flag in FLAG.findall(rest) if flag not in flags]
            problems += [f"{path.name}: {action} has no {flag}" for flag in unknown]
    assert problems == []


def test_commands_are_found():
    found = {sub for path in skill_files() for sub, _ in commands(path, PIPELINE)}
    assert {"init", "check", "plan", "run", "resume", "status", "extend"} <= found


def test_command_scanner_sees_flags_and_continuations(tmp_path):
    sample = tmp_path / "sample.md"
    sample.write_text(
        "`python scripts/pipeline.py status --run RUN --json` and\n"
        "python scripts/pipeline.py extend --from-run A \\\n  --dry-run > out.txt --ignored\n"
    )
    found = list(commands(sample, PIPELINE))
    assert [(sub, FLAG.findall(rest)) for sub, rest in found] == [
        ("status", ["--run", "--json"]),
        ("extend", ["--from-run", "--dry-run"]),
    ]


def test_no_tool_versions_in_skills():
    hits = [
        f"{path.name}: {match}"
        for path in skill_files()
        for match in VERSION.findall(outside_text_blocks(path))
    ]
    assert hits == []
