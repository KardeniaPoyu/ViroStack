"""MEGAHIT receives an explicit absolute memory budget derived from the rule resource."""

import json, os, re, subprocess, sys
import sys
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "workflow/scripts"))
from control.modules import all_rule_files  # noqa: E402

SCRIPT = ROOT / "workflow/scripts/reads/process.py"


def fake_megahit(tmp_path):
    bindir = tmp_path / "bin"
    bindir.mkdir()
    tool = bindir / "megahit"
    tool.write_text(
        '#!/bin/sh\nout=""\nwhile [ $# -gt 0 ]; do [ "$1" = "-o" ] && out="$2"; shift; done\n'
        'mkdir -p "$out" && printf ">c1\\nACGT\\n" > "$out/final.contigs.fa"\n'
    )
    tool.chmod(0o755)
    return {**os.environ, "PATH": f'{bindir}{os.pathsep}{os.environ["PATH"]}'}


def assemble(tmp_path, *extra):
    for name in ("r1.fq", "r2.fq"):
        (tmp_path / name).write_text("@r\nA\n+\nI\n")
    log = tmp_path / "megahit.log"
    result = subprocess.run(
        [
            sys.executable,
            str(SCRIPT),
            "--task",
            "assembly",
            "--read1",
            str(tmp_path / "r1.fq"),
            "--read2",
            str(tmp_path / "r2.fq"),
            "--output",
            str(tmp_path / "out"),
            "--work",
            str(tmp_path / "work"),
            "--log",
            str(log),
            "--threads",
            "2",
            "--settings",
            json.dumps(yaml.safe_load((ROOT / "config/modules/assembly.yaml").read_text())),
            *extra,
        ],
        capture_output=True,
        text=True,
        env=fake_megahit(tmp_path),
    )
    return result, log


def test_memory_budget_is_eighty_percent_of_decimal_mb(tmp_path):
    result, log = assemble(tmp_path, "--memory-mb", "128000")
    assert result.returncode == 0, result.stderr
    command = json.loads(re.search(r"command: (\[.*\])", log.read_text()).group(1))
    assert command[command.index("-m") + 1] == "102400000000"
    assert (tmp_path / "out/contigs.fna").is_file()


def test_assembly_requires_positive_memory(tmp_path):
    for index, extra in enumerate(((), ("--memory-mb", "0"))):
        case = tmp_path / str(index)
        case.mkdir()
        result, _ = assemble(case, *extra)
        assert result.returncode != 0 and "positive --memory-mb" in result.stderr


def test_rule_passes_resource_to_wrapper():
    # The rule lives in workflow/rules/reads.smk or, once cut out (E3), in modules/assembly/rules.smk.
    text = next(t for t in (p.read_text() for p in all_rule_files(ROOT)) if "rule assemble_reads" in t)
    block = text[text.index("rule assemble_reads") :]
    assert "--memory-mb {resources.mem_mb}" in block and "mem_mb=" in block
