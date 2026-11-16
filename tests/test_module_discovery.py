"""A module is added by creating a directory only (work plan E1): discovery, defaults, rules, conformance."""

import shutil
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow/scripts"))
from control.config import BUILTIN_MODULES, MODULES  # noqa: E402

EXAMPLE = ROOT / "examples/modules/contig_stats"
COPIED = ("workflow", "config", "scripts", "resources", "profiles")


def checkout_with_example(tmp_path):
    copy = tmp_path / "checkout"
    for name in COPIED:
        shutil.copytree(ROOT / name, copy / name, ignore=shutil.ignore_patterns("__pycache__", ".snakemake"))
    shutil.copytree(EXAMPLE, copy / "modules/contig_stats")
    return copy


def python(copy, code):
    result = subprocess.run([sys.executable, "-c", code], cwd=copy, capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    return result.stdout.strip()


def test_this_checkout_ships_only_the_builtin_modules():
    assert MODULES == BUILTIN_MODULES and not (ROOT / "modules").exists()


def test_a_copied_directory_becomes_a_module(tmp_path):
    copy = checkout_with_example(tmp_path)
    out = python(
        copy,
        "import sys; sys.path.insert(0, 'workflow/scripts')\n"
        "from pathlib import Path\n"
        "from control.config import MODULES, load_module_defaults\n"
        "from control.stages import load_stages\n"
        "print(MODULES[-1], load_module_defaults(Path('.'))['contig_stats'])\n"
        "print([name for name, members in load_stages(Path('.'), MODULES) if 'contig_stats' in members])",
    )
    assert out.splitlines() == ["contig_stats {'min_length_bp': 1000}", "['quantify']"]
    conform = subprocess.run(
        [sys.executable, "scripts/module_conformance.py"], cwd=copy, capture_output=True, text=True
    )
    assert conform.returncode == 0 and "contig_stats: conforms" in conform.stdout
    rules = copy / "modules/contig_stats/rules.smk"
    rules.write_text(rules.read_text().replace("        benchmark:\n", "        # benchmark removed\n", 1))
    broken = subprocess.run(
        [sys.executable, "scripts/module_conformance.py"], cwd=copy, capture_output=True, text=True
    )
    assert broken.returncode == 1 and "no benchmark:" in broken.stdout


@pytest.mark.skipif(shutil.which("snakemake") is None, reason="Snakemake controller unavailable")
def test_the_discovered_module_plans_its_rule(tmp_path):
    copy = checkout_with_example(tmp_path)
    out = python(
        copy,
        "import importlib.util, subprocess, sys\n"
        "spec = importlib.util.spec_from_file_location('pf', 'scripts/plan_fingerprint.py')\n"
        "pf = importlib.util.module_from_spec(spec); spec.loader.exec_module(pf)\n"
        "from pathlib import Path\n"
        f"project = Path({str(tmp_path / 'project')!r})\n"
        "config = pf.make_project(project, {'contig_stats': {'enabled': True}})\n"
        "print(pf.dry_run(config, project).stdout)",
    )
    assert "rule contig_stats:" in out and "results/contig_stats/S2/lengths.tsv" in out


def conformance(copy):
    return subprocess.run(
        [sys.executable, "scripts/module_conformance.py"], cwd=copy, capture_output=True, text=True
    )


def test_an_output_without_ensure_does_not_conform(tmp_path):
    copy = checkout_with_example(tmp_path)
    rules = copy / "modules/contig_stats/rules.smk"
    text = rules.read_text()
    rules.write_text(text.replace("table=ensure(", "table=(", 1).replace(", non_empty=True)", ")", 1))
    broken = conformance(copy)
    assert broken.returncode == 1 and "output not wrapped in ensure()" in broken.stdout


def test_a_hard_coded_path_does_not_conform(tmp_path):
    copy = checkout_with_example(tmp_path)
    rules = copy / "modules/contig_stats/rules.smk"
    text = rules.read_text()
    old = 'CTX.log("contig_stats", "{sample}.log")'
    assert old in text
    rules.write_text(text.replace(old, '"logs/contig_stats/{sample}.log"', 1))
    broken = conformance(copy)
    assert broken.returncode == 1 and "log path not from CTX.result/CTX.work/CTX.log" in broken.stdout


def test_directive_entries_reads_inline_and_block_values():
    from control.modules import directive_entries

    body = (
        "        input:\n            contigs=x,\n"
        "        output:\n            a=ensure(CTX.result('m', 'a'),\n                non_empty=True),\n"
        "            b=directory(CTX.work('m', 'b')),\n"
        "        log: CTX.log('m', 'x.log')\n"
    )
    assert directive_entries(body, "output") == [
        "a=ensure(CTX.result('m', 'a'), non_empty=True),",
        "b=directory(CTX.work('m', 'b')),",
    ]
    assert directive_entries(body, "log") == ["CTX.log('m', 'x.log')"]
    assert directive_entries(body, "benchmark") == []
