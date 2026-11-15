"""The thin plugins carry only pointer skills, in step with the repository's own skills."""

import json
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PLUGIN = ROOT / "plugins/virostack"


def front(path):
    match = re.match(r"---\n(.*?)\n---\n", path.read_text(), flags=re.S)
    return dict(line.split(":", 1) for line in match.group(1).splitlines())


def test_plugin_skills_point_at_the_repository_skills():
    names = sorted(path.parent.name for path in (ROOT / "skills").glob("*/SKILL.md"))
    assert sorted(path.parent.name for path in (PLUGIN / "skills").glob("*/SKILL.md")) == names
    for name in names:
        plugin, real = PLUGIN / f"skills/{name}/SKILL.md", ROOT / f"skills/{name}/SKILL.md"
        assert front(plugin) == front(real), f"{name}: description out of step with skills/{name}/SKILL.md"
        assert f"skills/{name}/SKILL.md" in plugin.read_text() and "virostack.lock" in plugin.read_text()


def test_manifests_and_marketplace():
    claude = json.loads((PLUGIN / ".claude-plugin/plugin.json").read_text())
    codex = json.loads((PLUGIN / "plugin.json").read_text())
    assert claude["name"] == codex["name"] == "virostack"
    assert codex["$schema"].startswith("https://agent-plugins.org/schemas/")
    market = json.loads((ROOT / ".claude-plugin/marketplace.json").read_text())
    assert {"name", "owner", "plugins"} <= set(market)
    assert all((ROOT / entry["source"]).is_dir() for entry in market["plugins"])
