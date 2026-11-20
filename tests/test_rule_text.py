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
    exists, read = rule_text.tree(ROOT)
    declarations = [path.relative_to(ROOT).as_posix() for path in rule_text.rule_declaration_paths(ROOT)]
    names = rule_text.ranked_entries(declarations, read)
    paths = [path for path, _ in rule_text.rule_text(names, exists, read)]
    included = [str(path.relative_to(ROOT)) for path in rule_files(ROOT)]
    assert paths == included[: len(paths)]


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


def test_a_cut_with_a_copied_header_is_identical_apart_from_headers():
    header = '"""Shared."""\n\nimport json\n\n'
    old = [
        (
            "workflow/rules/s.smk",
            header + 'if CTX.enabled("a"):\n    A = 1\n\n\nif CTX.enabled("b"):\n    B = 2\n',
        )
    ]
    new = [
        ("modules/a/rules.smk", header + 'if CTX.enabled("a"):\n    A = 1\n'),
        ("workflow/rules/s.smk", header + 'if CTX.enabled("b"):\n    B = 2\n'),
    ]
    (old_bodies, old_headers), (new_bodies, new_headers) = map(rule_text.without_headers, (old, new))
    assert rule_text.compare(old_bodies, new_bodies) == [] and new_headers <= old_headers
    assert rule_text.compare(old, new)  # not byte-identical
    edited = [new[0], ("workflow/rules/s.smk", header + 'if CTX.enabled("b"):\n    B = 3\n')]
    assert rule_text.compare(old_bodies, rule_text.without_headers(edited)[0])


def test_check_prints_why_it_failed(capsys, monkeypatch):
    files = {"workflow/Snakefile": 'RULE_FILES = (\n    "a",\n)\n', "workflow/rules/a.smk": "A = 1\n"}
    edited = {**files, "workflow/rules/a.smk": "A = 2\n"}
    monkeypatch.setattr(rule_text, "commit", lambda repo, rev: (lambda p: p in files, lambda p: files[p]))
    monkeypatch.setattr(rule_text, "tree", lambda repo: (lambda p: p in edited, lambda p: edited[p]))
    monkeypatch.setattr(rule_text, "commit_declarations", lambda repo, rev: [])
    monkeypatch.setattr(rule_text, "rule_declaration_paths", lambda repo: [])
    for flags in ([], ["--ignore-headers"]):
        assert rule_text.main(["check", *flags]) == 1
        assert "rule text differs" in capsys.readouterr().out
