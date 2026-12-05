"""Every built-in rule records its runtime and memory (``benchmark:``), so resource gates have data."""

import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RULE = re.compile(r"^\s*rule\s+\w+\s*:", re.M)


def test_every_rule_has_a_benchmark():
    missing = []
    for path in sorted([*(ROOT / "modules").rglob("*.smk"), *(ROOT / "workflow/rules").rglob("*.smk")]):
        text = path.read_text()
        rules = RULE.findall(text)
        if rules and len(rules) != text.count("benchmark:"):
            missing.append(
                f"{path.relative_to(ROOT)}: {len(rules)} rules, {text.count('benchmark:')} benchmarks"
            )
    assert not missing, missing
