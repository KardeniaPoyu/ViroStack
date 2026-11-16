"""Every option a script's parser requires appears in the shell command of each rule that calls it.

DAG dry-runs never execute commands, so a rule that omits a required argument only fails on a real
run (found by the end-to-end HPC test: --settings became required while three steps never passed it).
"""

import argparse
import importlib.util
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "workflow/scripts"))
from control.modules import all_rule_files  # noqa: E402

SCRIPTS = ROOT / "workflow/scripts"
RULE = re.compile(r"^\s*rule (\w+):", re.MULTILINE)
SCRIPT = re.compile(r'script=(?:CTX\.script\("([^"]+)"\)|(\w+))')
ASSIGNED = re.compile(r'^\s*(\w+)\s*=\s*CTX\.script\("([^"]+)"\)', re.MULTILINE)


class Captured(Exception):
    def __init__(self, parser):
        self.parser = parser


def required_options(relative: str):
    """Option strings argparse marks required in the script's main(), or None if it cannot be loaded."""
    path = SCRIPTS / relative
    sys.path[:0] = [str(path.parent), str(SCRIPTS)]
    original, argv = argparse.ArgumentParser.parse_args, sys.argv

    def stop(self, args=None, namespace=None):
        raise Captured(self)

    argparse.ArgumentParser.parse_args = stop
    sys.argv = [str(path)]
    try:
        spec = importlib.util.spec_from_file_location("rulecheck_" + path.stem, path)
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        module.main()
    except Captured as captured:
        return {a.option_strings[0] for a in captured.parser._actions if a.required and a.option_strings}
    except (ImportError, SystemExit, AttributeError, TypeError):
        return None
    finally:
        argparse.ArgumentParser.parse_args, sys.argv = original, argv
        del sys.path[:2]
    return None


def rule_calls():
    """(rule file, rule name, script, flags used in its shell command)."""
    for smk in all_rule_files(ROOT):
        text = smk.read_text()
        variables = dict(ASSIGNED.findall(text))
        starts = [m.start() for m in RULE.finditer(text)] + [len(text)]
        for start, end in zip(starts, starts[1:]):
            block = text[start:end]
            found = SCRIPT.search(block)
            script = found and (found.group(1) or variables.get(found.group(2)))
            if not script or "shell:" not in block:
                continue
            shell = block[block.index("shell:") :]
            yield (
                str(smk.relative_to(ROOT)),
                RULE.match(block).group(1),
                script,
                set(re.findall(r"(--[a-z][\w-]*)", shell)),
            )


def test_rules_pass_every_required_option():
    checked, unloadable, missing = 0, set(), []
    for smk, rule, script, flags in rule_calls():
        required = required_options(script)
        if required is None:
            unloadable.add(script)
            continue
        checked += 1
        missing += [f"{smk} rule {rule}: {script} needs {option}" for option in sorted(required - flags)]
    assert missing == []
    assert checked >= 20, f"only {checked} rule commands checked; unloadable scripts: {sorted(unloadable)}"
