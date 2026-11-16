"""scripts/rule_text.py: a module move leaves the rule text Snakemake reads byte-identical (work plan E3)."""

import importlib.util
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow/scripts"))
from control.config import rule_files  # noqa: E402

spec = importlib.util.spec_from_file_location("rule_text", ROOT / "scripts/rule_text.py")
rule_text = importlib.util.module_from_spec(spec)
spec.loader.exec_module(rule_text)


def test_it_reads_the_snakefile_order_as_the_workflow_does():
    names = rule_text.entries((ROOT / "workflow/Snakefile").read_text())
    exists, read = rule_text.tree(ROOT)
    paths = [path for path, _ in rule_text.rule_text(names, exists, read)]
    assert paths == [str(path.relative_to(ROOT)) for path in rule_files(ROOT, names)]


def fake(files):
    return (lambda path: path in files), (lambda path: files[path])


def test_a_moved_file_is_identical_and_listed():
    old = rule_text.rule_text(
        ("a", "b"), *fake({"workflow/rules/a.smk": "A\n", "workflow/rules/b.smk": "B\n"})
    )
    new = rule_text.rule_text(
        ("a", "b"), *fake({"workflow/rules/a.smk": "A\n", "modules/b/rules.smk": "B\n"})
    )
    assert rule_text.compare(old, new) == []
    assert rule_text.moves(old, new) == ["workflow/rules/b.smk -> modules/b/rules.smk"]


def test_an_edit_or_a_new_order_is_a_difference():
    files = {"workflow/rules/a.smk": "A\n", "workflow/rules/b.smk": "B\n"}
    old = rule_text.rule_text(("a", "b"), *fake(files))
    edited = rule_text.rule_text(("a", "b"), *fake({**files, "workflow/rules/b.smk": "B2\n"}))
    assert rule_text.compare(old, edited) == [
        "rule text differs from line 2 of the joined text (in workflow/rules/b.smk)"
    ]
    assert rule_text.compare(old, rule_text.rule_text(("b", "a"), *fake(files)))
