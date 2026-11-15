#!/usr/bin/env python3
"""Check local documentation links and configuration-template module coverage."""

import re
import sys
from pathlib import Path

import yaml

repo = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(repo / "workflow/scripts"))
from control.config import BUILTIN_MODULES as MODULES

config = yaml.safe_load((repo / "config/config.yaml").read_text())
assert set(config["modules"]) == set(MODULES), "Root configuration must list every module"
for name, item in config["modules"].items():
    assert not item["enabled"], f"{name} must default to disabled"
    assert (repo / "config" / item["config"]).is_file(), f"{name} module template missing"

docs = [repo / "README.md", repo / "CONTRIBUTING.md", repo / "config/README.md"]
for directory in ("docs", "examples", "skills", ".test"):
    docs.extend((repo / directory).rglob("*.md"))
for doc in docs:
    for link in re.findall(r"\]\(([^)]+)\)", doc.read_text()):
        target = link.split("#", 1)[0]
        if target and ":" not in target and not target.startswith("/"):
            assert (doc.parent / target).exists(), f"{doc.relative_to(repo)}: missing {target}"
print("Module template coverage and local documentation links: OK")
