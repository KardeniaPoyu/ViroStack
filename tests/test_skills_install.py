"""`pipeline.py skills install` writes small pointer skills and never overwrites a foreign skill."""

import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow/scripts"))
from control import skills_install  # noqa: E402

PIPELINE = [sys.executable, str(ROOT / "scripts/pipeline.py"), "skills"]


def run(*args):
    return subprocess.run([*PIPELINE, *args], capture_output=True, text=True)


def test_install_writes_pointers_that_name_the_full_skill(tmp_path):
    assert run("status", "--dir", str(tmp_path)).returncode == 1
    result = run("install", "--dir", str(tmp_path))
    assert result.returncode == 0, result.stderr
    for skill in skills_install.repository_skills(ROOT):
        text = (tmp_path / skill.name / "SKILL.md").read_text()
        assert f"name: {skill.name}\ndescription: {skill.description}\n" in text
        assert str(skill.path) in text and skill.path.is_file()
        assert len(text.splitlines()) < 20
    assert run("status", "--dir", str(tmp_path)).returncode == 0
    assert "unchanged" in run("install", "--dir", str(tmp_path)).stdout


def test_stale_pointer_is_refreshed_and_foreign_skill_kept(tmp_path):
    run("install", "--dir", str(tmp_path))
    stale = tmp_path / "virome-use/SKILL.md"
    stale.write_text(stale.read_text().replace(str(ROOT), "/old/checkout"))
    foreign = tmp_path / "virome-maintain/SKILL.md"
    foreign.write_text("---\nname: virome-maintain\ndescription: someone else's\n---\n")
    assert run("status", "--dir", str(tmp_path)).returncode == 1
    result = run("install", "--dir", str(tmp_path))
    assert "updated   virome-use" in result.stdout and "foreign" in result.stdout
    assert str(ROOT) in stale.read_text()
    assert "someone else's" in foreign.read_text()


def test_agents_file_tells_assistants_to_offer_the_install():
    text = (ROOT / "AGENTS.md").read_text()
    assert "pipeline.py skills status" in text and "pipeline.py skills install" in text
    assert (ROOT / "CLAUDE.md").read_text().strip() == "@AGENTS.md"
